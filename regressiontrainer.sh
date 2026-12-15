#!/bin/bash

usage(){
echo "
Written by Brian Bushnell, Amber, Neptune
Last modified December 11, 2026

Description:  Trains a feed-forward network for CONTINUOUS outputs and writes it in
BBNet format, byte-compatible with everything that consumes BBNets.  Differs from
train.sh (ml.Trainer): pure MSE regression with no balancing, cutoffs or FPR/FNR
machinery; Adam with cosine learning-rate decay; mini-batches; and input
standardization learned from the data and folded into the first layer at export, so
the saved net consumes RAW inputs.  Do not standardize upstream.

Input is streamed into one float array per sample, so memory scales with the sample
count rather than the file size and is not limited by one giant Java array.
The output file is a checkpoint: it is rewritten every time validation MSE improves
over the previous best, not only at the end, so a job killed mid-run (node failure,
preemption) loses at most the epochs since its last improvement, not the whole run.
Each checkpoint records its epoch in the .bbnet header, so a plain netin= resume with
the same epochs= auto-continues the cosine LR schedule instead of restarting it at
full strength on an already-trained net -- see netin= and startepoch= below.
After writing, the net is reloaded and checked against the in-memory model; the
'round-trip check' line must read (OK) or the output is not trustworthy.

Usage:  regressiontrainer.sh in=<data.tsv> out=<net.bbnet> dims=<16,32,1> [valin=<heldout.tsv>]

Example:
  regressiontrainer.sh in=training.tsv out=net.bbnet dims=48,64,32,1 epochs=100 final=sigmoid

Input format:  same as train.sh — a '#dims <in> <out>' header line, then
tab-delimited floats: <in> input columns followed by <out> target columns.

Required parameters:
in=<file>       Training vectors, tab-delimited with a '#dims' header.
valin=<file>    Optional external validation vectors in the same format.  These rows
                are never trained on and are excluded from normalization statistics.
                Do not combine this with vfraction>0.
out=<file>      Output network, in BBNet format.
dims=48,64,32,1 Layer widths: inputs, hidden..., outputs.  The last entry sets the
                output width; more than one output is supported and the loss is
                summed squared error across them.  Optional if netin= is given.

Training parameters:
epochs=60       Total passes over the training data.  With netin=, this is the
                ABSOLUTE target across the whole training history, not how many more
                epochs this run adds -- e.g. resuming a net checkpointed at epoch 12
                needs epochs>12 to train any further.
startepoch=0    Epoch to resume the cosine LR schedule and checkpoint numbering from;
                0 means auto-detect from the loaded net's own recorded epoch (see
                netin= above).  Set explicitly to override auto-detection (a
                stale/missing header, or a deliberate LR-schedule reset). Use 1
                for a new recovery budget starting from inherited weights.
                Note: this does not restore Adam's momentum/variance
                state, which is not stored in the .bbnet format, so a resumed run's
                first step is still a smaller, LR-scaled kick relative to training
                straight through without interruption.
printevery=0    How often (in epochs) to print a summary line.  0 means auto:
                min(5, max(1, epochs/20)) -- a short run (e.g. epochs=20) prints every
                epoch, a long run stays capped at one line per 5 epochs.  Set
                explicitly to override either way.
batch=8192      Mini-batch size.
lr=0.003        (alpha) Learning rate.  Set this explicitly; alpha is an alias and a
                stale alpha= in a script will silently override.
lrfloorfraction=0  Fraction of lr reached at the last absolute epoch, in [0,1].
                0 preserves the original cosine schedule exactly. A positive
                value uses the full epoch interval; .01 gives a one-percent floor.
                A one-epoch run uses the initial rate.
wd=1e-4         Weight decay.
bungeelambda=0  Restoring strength for bsig/btanh hidden neurons; 0 is leak-only.
                Finite and nonnegative. Uses mean over all bungee hidden neurons,
                then the same row-weighted batch mean as the task loss. Reported
                training/validation MSE remains the prediction loss alone.
seed=1          RNG seed; identical seeds reproduce identical nets.
vfraction=0.1   Fraction of training-file rows held out for validation.  The default
                is unused when valin= is supplied; explicitly setting vfraction>0
                with valin= is an error.

Network shape:
final=rslog     Output activation: linear, rslog, or sigmoid.  DEFAULT IS RSLOG,
                WHICH IS UNBOUNDED.  Set it explicitly whenever the output range
                matters (for example when computing calibration error), or you may
                get values well outside [0,1] that look plausible.  Sigmoid requires
                targets in [0,1] and saturates at exactly 0 and 1.
hidden=tanh     Hidden activations.  One name is uniform; a comma-separated list
                assigns one per cell at random from the set, seeded and reproducible
                (e.g. hidden=tanh,swish,sig).  Names: tanh sig rslog msig swish esig
                emsig bell linear bsig btanh. Bungee functions use epsilon=0.01.
                Default tanh is also the fastest path.
netin=<file>    Continue training from an existing .bbnet instead of random
                initialization.  dims= may then be omitted; the net supplies it.
                Training runs in raw input space because the saved net already has
                its standardization folded in.  The extraction is verified against
                the source net before training starts and refuses to run if it
                disagrees.
                A bungee source preserves its saved per-node hidden functions:
                omit hidden= and specify bungeelambda= explicitly on continuation.
                Its epsilon, lambda and reduction metadata must be present and
                valid; missing new-lineage metadata is rejected. Explicit lambda
                may change strength, but epsilon/reduction must stay compatible.
preservenative=f  Continue from the exact saved hidden/output functions, structural
                mask (including connected zero weights), and input normalization
                and clipping. Explicit normalization remains explicit; it is not
                folded into weights again. Requires netin; omit hidden= and final=. Supports
                unpartitioned block-size-one networks; rejects padding and weight
                normalization. Every supplied input is checked against the source
                before updates. Writes full-precision explicit sparse checkpoints
                so absent edges and connected zeros remain distinct. Requires a
                nonempty validation set. Does not restore Adam or RNG state.

Performance:
simd=f          Train in float using vectorized kernels.  Measured 1.46x on a narrow
                net and 3.39x on a wide one, with no quality difference; benefit
                scales with layer width.  Results are close to but not bit-identical
                to the scalar path, so it is off by default.
threads=1       SIMD gradient workers.  Values above 1 require simd=t.  Each worker
                owns a full gradient copy; ranges and reduction order are fixed and
                reproducible, while gradient reduction and Adam remain serial.
                threads=1 preserves the historical SIMD accumulation path exactly.
                More workers are not automatically faster; benchmark the intended
                network and batch size before relying on them.  As of 2026-08-31,
                threads>1 also parallelizes validate() across the same worker pool
                (validate() was previously single-threaded regardless of threads=,
                and could dominate per-epoch wall time on wide nets/large validation
                sets -- see mag-qc results/regressiontrainer_validate_singlethreaded_
                finding_v1.md).
vsimd=f         Run validate() through the float/SIMD forward pass instead of the
                default double-precision scalar path.  Requires simd=t; independent
                of, and off by default even when, threads>1 -- kept separately gated
                so a precision change here is never confused with the threads=
                parallelization above.  Results are close to but not bit-identical
                to the double path (same class of difference simd=t already accepts
                for training).
validatenative=f  (vnative) Select checkpoints using native CellNet FP32
                predictions on every validation row, with double error accumulation.
                Uses raw inputs after folding normalization into the export weights.
                Requires lossless 32-bit A48 output and vsimd=f. Without
                preservenative, the network and output must be dense. Validation
                is serial; native inference SIMD follows the runtime settings.
                The selected serialized network must reproduce every monitor
                prediction and the full monitor loss exactly on readback.
initialcandidate=f  Include the unchanged starting model before optimizer updates.
                Its epoch is the effective start minus one. Strict improvement
                selects a checkpoint; an exact tie keeps the earliest candidate.
                All requested epochs still run even if the initial model wins.
outmetrics=<file>  Optional full-precision per-candidate TSV: epoch, update count,
                learning rate, online training loss, validation loss, best loss
                and whether this candidate improved the retained checkpoint.
                The initial row has NA for rate and online training loss.
                Native validation, initial candidates and metrics each require
                nonempty validation data. Existing outputs remain protected by
                ow=f; this run may replace its own checkpoint as it improves.
pad8=f          Round hidden layers up to a multiple of 8.  Not a speedup: wall time
                is unchanged while the net does about 11% more arithmetic, so it buys
                capacity rather than time.

Options that were measured NEUTRAL or HARMFUL on synthetic data.  All default off.
Treat them as unproven rather than recommended, and measure on your own data:
density=1       Fraction of hidden-layer edges to keep; the output layer stays dense.
                Produces a smaller model but NOT a faster run, since pruned weights
                remain zeros in dense arrays.
density1=0      Density override for the first hidden layer; 0 uses density.
edgeblock=1     Block size for structured sparsity.  Use 8 to let sparse kernels
                vectorize.
sparse=f        Gather only live edges instead of multiplying through pruned zeros.
                Measured 26% SLOWER at density=0.75 and only 9% faster at
                density=0.25 on a wide net; the gather costs about what it saves.
sort=f          Prioritize high-error and stale samples instead of visiting all
                uniformly.  Measured a wash at equal compute.
setsize=0       Training samples visited per epoch when sort=t; 0 means all.
normalize=f     Z-score weight standardization during training.  Measured 88x WORSE
                on synthetic data at the default strength.
normfactor=0.125  Blend strength for normalize.
normshrink=0.999  Per-application decay of that strength.

Robustness:
checkexp=f      Scan input for scientific notation, which the fast float parser
                misreads silently.  Costs about 8% of load time, so it is off by
                default; BBTools tools do not emit exponent notation.  Turn it on for
                vector files produced elsewhere, or check yourself with
                'grep -c \"[eE]\" file.tsv' (must be 0).
fjpd=f          (forcejavaparsedouble) Force exact float parsing everywhere.
overwrite=t     (ow) Overwrite an existing output file.

Java Parameters:
-Xmx            Set max memory.  Vectors are held in RAM: budget roughly
                rows * 4 * (inputs + outputs) bytes, plus roughly 40-50 bytes per row
                for array headers/references and the model/JVM overhead.  Five million
                rows of 48 inputs needs about 1.2 GB, so -Xmx2g is
                generally comfortable.  Do not
                size from observed RSS under a default heap; the JVM takes far more
                than it needs and you will over-request several-fold.
-eoom           Exit on out-of-memory.
-da             Disable assertions.

Please contact Brian Bushnell at bbushnell@lbl.gov if you encounter any problems.
"
}

if [ -z "$1" ] || [ "$1" = "-h" ] || [ "$1" = "--help" ]; then
	usage
	exit
fi

resolveSymlinks(){
	local resolved
	SCRIPT="$(cd "$(dirname "$0")" && pwd)/$(basename "$0")"
	while [ -h "$SCRIPT" ]; do
		DIR="$(dirname "$SCRIPT")"
		resolved="$(readlink "$SCRIPT")"
		if [ "${resolved#/}" = "$resolved" ]; then
			SCRIPT="$DIR/$resolved"
		else
			SCRIPT="$resolved"
		fi
	done
	DIR="$(cd "$(dirname "$SCRIPT")" && pwd)"
	if [ -f "$DIR/bbtools.jar" ]; then
		CP="$DIR/bbtools.jar"
	else
		CP="$DIR/current/"
	fi
}

setEnv(){
	. "$DIR/javasetup.sh"
	. "$DIR/memdetect.sh"

	parseJavaArgs "--xmx=8g" "--xms=8g" "--percent=60" "--mode=auto" "$@"
	setEnvironment
}

launch() {
	CMD="java $EA $EOOM $SIMD $XMX $XMS -cp $CP ml.RegressionTrainer $@"
	echo "$CMD" >&2
	java $EA $EOOM $SIMD $XMX $XMS -cp "$CP" ml.RegressionTrainer "$@"
}

resolveSymlinks
setEnv "$@"
launch "$@"
