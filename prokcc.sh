#!/usr/bin/env bash
# Native assembly-batch completeness/contamination client.
set -o pipefail
NUMA=auto
multipleNumaNodes(){
  local nodes part start end previous=-1 multiple=false
  local -a parts
  local topology=${1:-/sys/devices/system/node/online}
  [[ -r $topology ]] || return 1
  { IFS= read -r nodes < "$topology"; } 2>/dev/null || return 1
  [[ $nodes =~ ^[0-9]+(-[0-9]+)?(,[0-9]+(-[0-9]+)?)*$ ]] || return 1
  IFS=, read -r -a parts <<< "$nodes"
  for part in "${parts[@]}"; do
    start=${part%%-*}; end=${part##*-}
    [[ ${#start} -le 18 && ${#end} -le 18 ]] || return 1
    start=$((10#$start)); end=$((10#$end))
    (( start > previous && end >= start )) || return 1
    if (( end > start || previous >= 0 )); then multiple=true; fi
    previous=$end
  done
  [[ $multiple == true ]]
}
usage(){
cat <<USAGE
Description:  Estimates completeness and contamination of prokaryotic assemblies.
              One FASTA file is one bin. Models load once for the whole batch.

Usage:  prokcc.sh in=<assembly.fa> out=<quality.tsv> <other arguments>
or
prokcc.sh <assembly.fa> <other arguments>

Examples:
prokcc.sh ecoli.fa
prokcc.sh in=bin.fa out=quality.tsv t=8 -Xmx8g
prokcc.sh in=bin1.fa,bin2.fa out=quality.tsv
prokcc.sh in=/directory/of/bins out=quality.tsv

File parameters:
in=<file>             Assembly FASTA, comma-separated files, or a directory.
                      A bare existing input file is also accepted. Directories
                      include FASTAs in sorted order, without recursion.
out=<file>            Optional TSV data output; omitted by default.
                      Use out=stdout for TSV on stdout; out=null discards TSV.
                      Results are published only after every bin succeeds.
summary=auto          Human-readable summary destination: auto, stderr, stdout,
                      null, or a file path. Auto uses stderr for one input file
                      and null for multiple files, including directory inputs.
                      A path is overwritten with plain text, even with ow=f.
                      Summary and TSV output must use separate destinations.
ow=t                  Overwrite existing output. Set ow=f to protect existing files.
config=<file>         Release configuration. Default: resources/prokcc/release.config
                      beside this installation. Relative resource paths use the
                      config directory; in/out/summary paths use the working directory.
rawtranslations=<file>  Optional ordered gene-translation TSV; also requires
                      rawtranslationsummary=<file> and expanded-family configuration.
rawtranslationsummary=<file>  Per-bin summary TSV for rawtranslations;
                      required when rawtranslations is set.
rawtranslationmetrics=f
                      Add gene GC and raw-dimer HH/CAGA beside protein length.
                      Measurements use each called CDS, including its stop codon.
                      This enables the seven-column export; absent preserves four columns.

Processing parameters:
t=<integer>           Defaults to available threads. Multiple bins use bin workers.
                      One bin with a caller profile and one gene model can use
                      up to 8 contig workers by default. singlecontigthreads=
                      explicitly allows up to 32, still bounded by t=, contig
                      count and assembly size.
taxaddress=refseq     QuickClade server for taxonomy. Input-header taxonomy is ignored.
taxmode=server        Taxonomy source: server or local. The local mode loads
                      the taxonomy sketch named by taxsketch. The validated
                      RefSeq local run completed at -Xmx32g.
taxsketch=../refseqSketchDDL_k25e5b32768.tsv.gz
                      Local taxonomy sketch file.
taxsketchsha80=78ff5f42dc7543348859
                      Expected sha80 for taxsketch; checked when local taxonomy loads.
v1.9 fixed choices:  taxdomain=, taxphylum=, passes=, pgmmode=,
                      errorcalibration=, and errorcalibrationsha80= cannot be
                      changed in this release.
normalsearch=t        Uses the normal candidate pool and reranking for taxonomy.
                      Set false for the legacy one-hit search. Normal server
                      search requires a server that acknowledges this mode.
deterministic=t       Preserves the reference inference arithmetic.
loadmode=serial       Resource loading: overlap, parallel, or serial. Independent of t=.
                      Set loadmode=overlap to overlap the taxonomy request
                      with caller startup for one server-classified genome
                      with a caller profile.
singleassignthreads=auto
                      Protein assignment workers for one genome using cascade.
                      Auto uses up to 8 from t=. Specify 1 through 64.
                      Set 1 to disable parallel assignment within a genome.
singlecontigthreads=auto
                      Contig workers for one genome with a shared caller model.
                      Auto uses up to 8 from t=. Specify 1 through 32,
                      bounded by t=. Set 1 to disable parallel contig calling.
familyassigner=cascade  Uses saved whole-gene assignment by default on assembly
                      and corpus routes. Requires an expanded-family configuration
                      and all three resource options below. Set exhaustive to
                      select the legacy backend; the explicit value default is
                      retained as an alias for exhaustive.
familyresource=family_sketches_key14  Saved family resource directory;
                      loaded once per batch.
familyresourcesha80=b0700d981ed4d6531bdb
                      sha80 of the family resource identity.tsv file.
familyassignmentconfig=assignment_v193.config
                      Matching whole-gene assignment settings.
                      Packaged settings skip the matrix alignment gate;
                      positional alignment and scoring decide.
                      In the settings file, set hbmonly=f to apply a matrix
                      alignment gate before the same positional scoring.
                      hbmband=0.5 selects a fixed band half as wide as the model;
                      hbmband=0 or 1 selects the dense matrix. The default dense
                      exceptions are families 3513, 3823 and 7628. Set
                      hbmdensefamilies=none to disable exceptions, or supply a
                      file with a family_id header to replace the exception list.
                      The reject network is enabled by default. Width 2048 with
                      14-bit keys uses the final fit on all 37,468 sources;
                      alternate geometry retains the previous fitted policy.
                      Set rejectnet=f in this file to disable it. An explicit
                      rejectnet model and its policy fields override the default.
                      Optional rejectnetfamilycutoffs supplies family_id/cutoff
                      rows below the global rejectnetthreshold; exemptions bypass
                      the filter. The table identity is recorded in the output.
                      The accepted policy uses width=2048, keybits=14, ddlreject=6, top=24,
                      minhitratio=0.25, overlap=12, ordinaryidentity=35,
                      lengthsdmultiplier=10, lengthleewayaa=12,
                      lengthmeanfraction=0.20, and hbmpatience=16 in this file.
                      Width 4096 / ddlreject=9 remains selectable with its matching resource.
                      keybits=16 remains selectable with a matching 16-bit resource.
                      ProkCC's in/out arguments determine assemblies and reports;
                      comparison-only I/O fields in this file are ignored.
                      This option changes family assignment only; it does not
                      select a different gene caller or network model.
assignmentstats=<file>  Optional exhaustive-family assignment statistics output;
                      rejected with familyassigner=cascade.
compositemode=worker  Composite sharing: locked or worker (private copies).
subnetmode=worker     Subnet sharing: locked or worker (private copies).
                      Subnet decoding uses up to 8 workers independently of sharing.
                      Diagnostic JVM options may be supplied in JAVA_TOOL_OPTIONS:
                      -Dbbtools.hbm.ondemand=false restores eager HBM construction.
                      -Dbbtools.magqc.subnetdecodethreads=1 decodes serially.
                      -Dbbtools.magqc.compositemetadatareuse=false rereads reporting
                      metadata instead of reusing the validated preloaded contract.
timings=f             Reports process-phase wall times to stderr when enabled.
timingdetail=f        Reports per-stage timing rows to stderr with timings=t.
verbose=f             Prints resource-loading and inference diagnostics to stderr.
swapnl=f              N is count and L is length by default. Set true to reverse
                      the N/L labels, as in stats.sh. Alias: swapln.
comperrormultiplier=1.0    Positive finite multiplier for completeness error.
contamerrormultiplier=1.0  Positive finite multiplier for contamination error.
selftest=f            Runs small CLI/input fixtures instead of scoring assemblies.

Java parameters:
-Xmx8g                Maximum heap. Allow room for models and per-worker state.
-ea                   Assertions enabled by default.
numa=${NUMA}            Enable JVM NUMA allocation when Linux reports multiple
                      online NUMA nodes; unavailable topology defaults to off.
                      Explicit numa=t or numa=f overrides automatic selection.
                      Leaves collector selection unchanged; G1 supports it from
                      Java 14. Older HotSpot JVMs also recognize the option,
                      but its effect depends on collector and platform.
                      Launcher-only: specify on the command line, not in config.
                      False adds no flag; external JVM options still apply.

Model installation:
Download prokcc_v1.9.3.tar from:
https://sourceforge.net/projects/bbmap/files/Resources/prokcc_v1.9.3.tar
Untar it in the BBTools resources/ directory to create resources/prokcc/.
The archive contains the matching configuration, models, and tables. Downloads
are manual. Model provenance is recorded in resources/prokcc/release_provenance.tsv.

Output:
Aligned human-readable reports default to stderr for one input file and are
suppressed for multiple files. Explicit summary= selects a destination for all
bins, one block per bin. Without out= or summary=stdout, stdout is empty.
Completeness, contamination, their errors, ANI, and coding
density are percentages in the screen reports. GC is a fraction.
The TSV contains completeness/contamination, raw model heads, predicted
absolute errors, taxonomy provenance, input sha80, reference name/TaxID/ANI,
contig Nx/Lx, genome size, GC, CDS/RNA counts, coding density, and MIMAG tier.
Scores, errors, ANI, GC, and coding density are fractions, not percentages;
error estimates are not confidence intervals. Missing reference metrics are NA.
The final column is per-bin worker time, excluding shared setup and publication.
USAGE
}
if [[ $# == 0 || $1 == -h || $1 == --help ]]; then usage; exit 0; fi
SCRIPT=$(readlink -f -- "${BASH_SOURCE[0]}") || exit 1
DIR=$(cd "$(dirname "$SCRIPT")" && pwd) || exit 1
if [[ -f $DIR/bbtools.jar ]]; then CP=$DIR/bbtools.jar; else CP=$DIR/current/; fi
source "$DIR/javasetup.sh" || exit 1
CLASS=prok.ProkCC
ARGS=(); JVM_ARGS=(); SELFTEST=''; CONFIG_GIVEN=false
for arg in "$@"; do
  case ${arg,,} in
    config=*) CONFIG_GIVEN=true; ARGS+=("$arg");;
    numa=*)
      case ${arg,,} in
        numa=t|numa=true) NUMA=true;;
        numa=f|numa=false) NUMA=false;;
        numa=auto) NUMA=auto;;
        *) echo 'numa must be auto, t or f' >&2; exit 2;;
      esac;;
    selftest=*)
      [[ -z $SELFTEST ]] || { echo 'Duplicate selftest flag' >&2; exit 2; }
      SELFTEST=${arg#*=}
      case ${SELFTEST,,} in
        t|true) CLASS=test.prot.MagQCAssemblyBatchTest;;
        f|false) ;;
        *) echo 'selftest must be t or f' >&2; exit 2;;
      esac;;
    --xmx=*|--xms=*|--mem=*|--percent=*|--mode=*|-xmx*|xmx=*|-xms*|xms=*|\
    -ea|-da|ea|da|-eoom|eoom|exitonoutofmemoryerror|-exitonoutofmemoryerror|\
    simd|simd=t|simd=true|simd=f|simd=false|nosimd) JVM_ARGS+=("$arg");;
    *) ARGS+=("$arg");;
  esac
done
if [[ $CLASS == prok.ProkCC && $CONFIG_GIVEN == false ]]; then
  DEFAULT_CONFIG=$DIR/resources/prokcc/release.config
  if [[ ! -f $DEFAULT_CONFIG ]]; then
    echo "Missing default model config: $DEFAULT_CONFIG" >&2
    echo 'Download https://sourceforge.net/projects/bbmap/files/Resources/prokcc_v1.9.3.tar' >&2
    echo "Untar it in the BBTools resources/ directory ($DIR/resources/) to create resources/prokcc/, then try again." >&2
    exit 1
  fi
  ARGS=("config=$DEFAULT_CONFIG" "${ARGS[@]}")
fi
parseJavaArgs --xmx=8g --xms=64m --mode=fixed "${JVM_ARGS[@]}" || exit 1
setEnvironment || exit 1
NUMA_ARGS=()
if [[ $NUMA == auto ]]; then
  if multipleNumaNodes; then NUMA=true; else NUMA=false; fi
fi
if [[ $NUMA == true ]]; then NUMA_ARGS=(-XX:+UseNUMA); fi
exec java $EA $EOOM $SIMD $XMX $XMS $PROXY "${NUMA_ARGS[@]}" -cp "$CP" "$CLASS" "${ARGS[@]}"
