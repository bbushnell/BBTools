#!/bin/sh

# javasetup.sh v1.23 - POSIX compliant
# Parses Java command-line arguments and sets up paths
# Authors: Brian Bushnell, Doug Jacobsen, Alex Copeland, Bryce Foster, Isla, Chloe
# Date: December 11, 2025

# Source memory detection script
# Check if DIR was already set by the calling script (new style)
if [ -n "$DIR" ]; then
	# New style - caller already resolved symlinks
	. "$DIR/memdetect.sh"
else
	# Old style - need to find our own directory
	# Use $0 for POSIX compatibility
	SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
	. "$SCRIPT_DIR/memdetect.sh"
fi

# Initialize global variables
XMX=""
XMS=""
XSS=""
EA="-ea"
EOOM=""
SIMD=""
SIMD_AUTO=""
PROXY=""
json=0
silent=0

# Detect if CPU supports AVX2 (or ARM NEON equivalent)
detectCPUVectorSupport() {
	if [ -f /proc/cpuinfo ]; then
		# x86_64: Check for AVX2 (256-bit minimum)
		if grep -q "avx2" /proc/cpuinfo; then
			return 0
		fi
		# x86_64: Check for AVX-512 (even better)
		if grep -q "avx512" /proc/cpuinfo; then
			return 0
		fi
		# ARM: Check for SVE (scalable, can support 256-bit+)
		# Note: SVE vector length is runtime-configurable, but typically 256-bit+
		if grep -q "sve" /proc/cpuinfo; then
			return 0
		fi
		# AArch64 Advanced SIMD (NEON) supports the fixed 128-bit backend.
		if grep -qw "asimd" /proc/cpuinfo; then
			return 0
		fi
	fi
	
	# macOS x86_64: Use sysctl for AVX2
	if command -v sysctl >/dev/null 2>&1; then
		if sysctl -a 2>/dev/null | grep -q "hw.optional.avx2.*: 1"; then
			return 0
		fi
		# Apple Silicon uses 128-bit Advanced SIMD; SVE is not required.
		if [ "$(sysctl -n hw.optional.neon 2>/dev/null)" = "1" ]; then
			return 0
		fi
	fi
	
	return 1
}

# Detect Java version (need 17+)
detectJavaVersion() {
	if ! command -v java >/dev/null 2>&1; then
		return 1  # Java not found
	fi
	
	# Get version string. JDK_JAVA_OPTIONS/_JAVA_OPTIONS/JAVA_TOOL_OPTIONS all make the JVM
	# print a "Picked up ..." (JDK_JAVA_OPTIONS: "NOTE: Picked up ...") line to stderr before
	# the real version line when set, so a plain `head -n 1` would capture that instead and
	# detectJavaVersion() would always report "not found" -- silently disabling SIMD
	# autodetection whenever any of those env vars are set. Grep for the two version-line
	# formats this function actually parses below, so only a real version line is kept.
	local version_output=$(java --version 2>&1 | grep -e "openjdk [0-9]" -e "java version" | head -n 1)
	
	# Extract major version number
	# Handles formats like:
	#   "openjdk 25 2025-09-16"
	#   "openjdk 17.0.1 2021-10-19"
	#   "java version "1.8.0_291""
	local major_version=0
	
	if echo "$version_output" | grep -q "openjdk [0-9]"; then
		# Modern format: "openjdk 25" or "openjdk 17.0.1"
		major_version=$(echo "$version_output" | sed -n 's/.*openjdk \([0-9]\+\).*/\1/p')
	elif echo "$version_output" | grep -q "java version"; then
		# Old format: "java version "1.8.0_291""
		major_version=$(echo "$version_output" | sed -n 's/.*"\(1\.\)\?\([0-9]\+\).*/\2/p')
	fi
	
	# Check if version >= 17
	if [ "$major_version" -ge 17 ] 2>/dev/null; then
		return 0
	fi
	
	return 1
}

# Auto-detect SIMD support
autoDetectSIMD() {
	if detectCPUVectorSupport && detectJavaVersion; then
		SIMD="--add-modules jdk.incubator.vector"
		SIMD_AUTO="simd"
		return 0
	fi
	return 1
}

# Normalize memory specification with intelligent defaults
# Args: 
#   $1 - memory string (e.g., "2", "4g", "512m")
#   $2 - prefix ("-Xmx" or "-Xms")
# Returns: normalized Java memory flag
normalizeMemory() {
	local mem="$1"
	local prefix="$2"
	
	# Strip excessive leading dashes (handle ---, ----, etc.)
	while [ "${mem#--}" != "$mem" ]; do
		mem="${mem#-}"
	done
	
	# Strip any existing prefix variations
	mem="${mem#-Xmx}"
	mem="${mem#-Xms}"
	mem="${mem#-Xss}"
	mem="${mem#Xmx}"
	mem="${mem#Xms}"
	mem="${mem#Xss}"
	mem="${mem#-xmx}"
	mem="${mem#-xms}"
	mem="${mem#-xss}"
	mem="${mem#xmx}"
	mem="${mem#xms}"
	mem="${mem#xss}"
	
	# Check if already has suffix (case-insensitive)
	case "$mem" in
		*[gGmMkK])
			# Check if it's all digits followed by suffix
			local digits="${mem%?}"
			case "$digits" in
				''|*[!0-9]*)
					# Not all digits, fall through
					;;
				*)
					# Already has suffix, normalize to lowercase
					mem=$(echo "$mem" | tr '[:upper:]' '[:lower:]')
					echo "${prefix}${mem}"
					return
					;;
			esac
			;;
	esac
	
	# Pure number - apply heuristic
	case "$mem" in
		''|*[!0-9]*)
			# Not a pure number, fall through to fallback
			;;
		*)
		# Get TOTAL installed physical memory in GB (not available)
		local physicalMemGB=0
		if [ -e /proc/meminfo ]; then
			local memTotal=$(grep '^MemTotal:' /proc/meminfo | awk '{print $2}')
			physicalMemGB=$((memTotal / 1024 / 1024))
		elif command -v sysctl >/dev/null 2>&1; then
			local totalMemBytes=$(sysctl -n hw.memsize 2>/dev/null)
			physicalMemGB=$((totalMemBytes / 1024 / 1024 / 1024))
		fi
		
		# Calculate 90% of physical memory (round up)
		local ninetyPercent=$(((physicalMemGB * 9 + 9) / 10))
		
		# Decision logic:
		# - Values < 20: always GB (JVM can't bootstrap with <20MB)
		# - Values > 1000: always MB (terabyte users should know better)
		# - Values 20-1000: GB if <= 90% of physical memory, else MB
		if [ "$mem" -lt 20 ]; then
			echo "${prefix}${mem}g"
		elif [ "$mem" -gt 1000 ]; then
			echo "${prefix}${mem}m"
		elif [ "$physicalMemGB" -eq 0 ] || [ "$mem" -le "$ninetyPercent" ]; then
			# If we can't detect memory, assume GB (safer)
			echo "${prefix}${mem}g"
		else
			echo "${prefix}${mem}m"
		fi
		return
		;;
	esac
	
	# Fallback: use as-is with prefix
	echo "${prefix}${mem}"
}

# Parse Java memory and other flags
# Arguments:
#   All command-line arguments
parseJavaArgs() {
	local setxmx=0
	local setxms=0
	local setxss=0
	local defaultXmx="4g"  # Default max heap
	local defaultXms=""	 # Default min heap (empty = same as Xmx)
	local defaultXss=""	 # Default thread stack (empty = wrapper/JVM default)
	local memPercent=84
	local memMode="auto"
	local simd_specified=0
	
	# Process all arguments
	for arg in "$@"; do
		# Tool-specific memory settings
		if [ "${arg%%=*}" = "--xmx" ]; then
			defaultXmx="$(echo "$arg" | cut -d= -f2)"
		elif [ "${arg%%=*}" = "--xms" ]; then
			defaultXms="$(echo "$arg" | cut -d= -f2)"
		elif [ "${arg%%=*}" = "--xss" ]; then
			defaultXss="$(echo "$arg" | cut -d= -f2)"
		elif [ "${arg%%=*}" = "--mem" ]; then
			# Legacy: sets both to same value
			defaultXmx="$(echo "$arg" | cut -d= -f2)"
			defaultXms=""  # Will copy from Xmx
		elif [ "${arg%%=*}" = "--percent" ]; then
			memPercent="$(echo "$arg" | cut -d= -f2)"
		elif [ "${arg%%=*}" = "--mode" ]; then
			memMode="$(echo "$arg" | cut -d= -f2)"
			
		# Fix broken Xmx flags - POSIX version using case
		# TODO: Probable bug - substring matching also treats out=/x/xmx_run.tsv as a heap flag.
		# Callers passing mixed tool/JVM args need anchored flag recognition; the seed-assay launcher filters first.
		elif case "$arg" in -*[xX][mM][xX]*|*[xX][mM][xX]*) true;; *) false;; esac; then
			# Extract the memory value part
			local value="$arg"
			# Remove leading dashes
			value="${value#-}"; value="${value#-}"; value="${value#-}"
			# Remove Xmx/xmx prefix (case insensitive)
			case "$value" in
				[xX][mM][xX]*) value="${value#[xX][mM][xX]}" ;;
			esac
			# Remove optional = sign
			value="${value#=}"
			XMX=$(normalizeMemory "$value" "-Xmx")
			setxmx=1
		elif case "$arg" in -*[xX][mM][sS]*|*[xX][mM][sS]*) true;; *) false;; esac; then
			# Extract the memory value part
			local value="$arg"
			# Remove leading dashes
			value="${value#-}"; value="${value#-}"; value="${value#-}"
			# Remove Xms/xms prefix (case insensitive)
			case "$value" in
				[xX][mM][sS]*) value="${value#[xX][mM][sS]}" ;;
			esac
			# Remove optional = sign
			value="${value#=}"
			XMS=$(normalizeMemory "$value" "-Xms")
			setxms=1
		elif case "$arg" in -[xX][sS][sS]*|[xX][sS][sS]*) true;; *) false;; esac; then
			# Extract the thread-stack value using the same JVM-flag convention.
			local value="$arg"
			value="${value#-}"; value="${value#-}"; value="${value#-}"
			case "$value" in
				[xX][sS][sS]*) value="${value#[xX][sS][sS]}" ;;
			esac
			value="${value#=}"
			XSS=$(normalizeMemory "$value" "-Xss")
			setxss=1
		
		# Assertion settings
		elif [ "$arg" = "-da" ] || [ "$arg" = "-ea" ]; then
			EA="$arg"
		elif [ "$arg" = "da" ] || [ "$arg" = "ea" ]; then
			EA="-$arg"
		
		# Out of memory handling
		elif [ "$arg" = "ExitOnOutOfMemoryError" ] || [ "$arg" = "exitonoutofmemoryerror" ] || [ "$arg" = "eoom" ]; then
			EOOM="-XX:+ExitOnOutOfMemoryError"
		elif [ "$arg" = "-ExitOnOutOfMemoryError" ] || [ "$arg" = "-exitonoutofmemoryerror" ] || [ "$arg" = "-eoom" ]; then
			EOOM="-XX:+ExitOnOutOfMemoryError"
		
		# SIMD instructions
		elif [ "$arg" = "simd" ] || [ "$arg" = "SIMD" ] || [ "$arg" = "simd=t" ] || [ "$arg" = "simd=true" ]; then
			SIMD="--add-modules jdk.incubator.vector"
			SIMD_AUTO="simd"
			simd_specified=1
		elif [ "$arg" = "simd=f" ] || [ "$arg" = "simd=false" ] || [ "$arg" = "nosimd" ]; then
			SIMD=""
			SIMD_AUTO=""
			simd_specified=1
		
		# Output format
		elif [ "$arg" = "json" ] || [ "$arg" = "json=t" ] || [ "$arg" = "json=true" ] || [ "$arg" = "format=json" ]; then
			json=1
		
		# Silence output
		elif [ "$arg" = "silent" ] || [ "$arg" = "silent=t" ] || [ "$arg" = "silent=true" ]; then
			silent=1

		# HTTPS proxy settings
		elif [ "${arg%%=*}" = "proxyhost" ]; then
			PROXY="$PROXY -Dhttps.proxyHost=$(echo "$arg" | cut -d= -f2)"
		elif [ "${arg%%=*}" = "proxyport" ]; then
			PROXY="$PROXY -Dhttps.proxyPort=$(echo "$arg" | cut -d= -f2)"
		fi
	done
	
	# Auto-detect SIMD if not explicitly specified
	if [ "$simd_specified" = "0" ]; then
		# Missing vector support is a normal scalar fallback, including under set -e.
		autoDetectSIMD || :
	fi
	
	# Handle Xmx (max heap)
	if [ "$setxmx" = "0" ]; then
		if [ "$memMode" = "fixed" ]; then
			XMX=$(normalizeMemory "$defaultXmx" "-Xmx")
		else
			detectMemory "$defaultXmx" "$memPercent" "$memMode"
			XMX="-Xmx${RAM}m"
		fi
	fi
	
	# Handle Xms (min heap)
	if [ "$setxms" = "0" ]; then
		if [ -n "$defaultXms" ] && [ "$memMode" = "fixed" ]; then
			# Use separate Xms default ONLY in fixed mode
			XMS=$(normalizeMemory "$defaultXms" "-Xms")
		else
			# For auto/partial mode OR no defaultXms: Xms = Xmx
			# This prevents Xms > Xmx due to separate rounding in detectMemory
			local substring=$(echo $XMX | cut -d'x' -f 2)
			XMS="-Xms$substring"
		fi
	fi
	
	# Handle case where user set one but not the other
	if [ "$setxmx" = "1" ] && [ "$setxms" = "0" ]; then
		# User set Xmx but not Xms - make them equal (ignore defaultXms)
		local substring=$(echo $XMX | cut -d'x' -f 2)
		XMS="-Xms$substring"
	elif [ "$setxms" = "1" ] && [ "$setxmx" = "0" ]; then
		# User set Xms but not Xmx - make Xmx at least as large as Xms
		local substring=$(echo $XMS | cut -d's' -f 2)
		XMX="-Xmx$substring"
	fi

	# Wrapper defaults remain in effect unless the user supplied an explicit -Xss.
	if [ "$setxss" = "0" ] && [ -n "$defaultXss" ]; then
		XSS=$(normalizeMemory "$defaultXss" "-Xss")
	fi
	
	z="$XMX"
	z2="$XMS"
}

# Setup environment paths based on the execution environment
setEnvironment() {
	if [ "$SHIFTER_RUNTIME" = "1" ]; then
		shifter=1
	elif [ -n "$EC2_HOME" ]; then
		PATH=/test1/binaries/bgzip:$PATH
		PATH=/test1/binaries/lbzip2/bin:$PATH
		PATH=/test1/binaries/sambamba:$PATH
		PATH=/test1/binaries/pigz2/pigz-2.4:$PATH
	elif [ -n "$NERSC_HOST" ]; then
		PATH=/global/cfs/cdirs/bbtools/bgzip:$PATH
		PATH=/global/cfs/cdirs/bbtools/lbzip2/bin:$PATH
		PATH=/global/cfs/cdirs/bbtools/samtools116/samtools-1.16.1:$PATH
		PATH=/global/cfs/cdirs/bbtools/java/jdk-17/bin:$PATH
		PATH=/global/cfs/cdirs/bbtools/pigz2/pigz-2.4:$PATH
	fi
}

# Get Java command with all the appropriate flags
# Arguments:
#   $@ - All command-line arguments
# Returns:
#   Echoes the complete Java command
getJavaCommand() {
	parseJavaArgs "$@"
	setEnvironment
	
	local JAVA_CMD="java $EA $EOOM $PROXY $XMX $XMS $XSS $SIMD"
	echo "$JAVA_CMD"
}

# Check if this script is being sourced or run directly
# In POSIX sh, we can't reliably detect sourcing, but this works in most cases
case "$0" in
	*javasetup.sh|javasetup.sh)
		# Being run directly
		getJavaCommand "$@"
		;;
	*)
		# Being sourced (or run with different name)
		:
		;;
esac
