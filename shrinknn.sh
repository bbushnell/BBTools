#!/bin/bash

usage(){
cat <<'HELP'
Written by Brian Bushnell and Fischl. Guide mode by Ganyu.

ShrinkNN prunes a native BBTools neural network and checks each proposed
reduction against a fixed validation set. Use a separate test set to
measure the selected network after shrinking.

Usage
  shrinknn.sh in=parent.bbnet out=shrunk.bbnet train=train.tsv validate=monitor.tsv

Example for node folding followed by edge pruning
  shrinknn.sh guide=t in=parent.bbnet out=shrunk.bbnet.gz train=train.tsv validate=monitor.tsv trainerconfig=recovery.config epochs=20 maxrounds=6 t=1

Run the example in a directory containing the named inputs, or substitute
your own paths. Use a native .bbnet from train.sh or regressiontrainer.sh.
Both modes require an unpartitioned network (no output_partition) with
edgeblocksize=1. Guide mode also requires a hidden layer and uses sigmoid,
tanh, rslog or linear activations. It rejects other activations before
creating its work directory.

Training and validation TSVs must be separate unweighted files, each
with one row per example. Each row has all network inputs followed by
all targets. For a network with two inputs and one target, the header is
#dims followed by a tab, 2, a tab and 1. A final tab and 0 is optional.

For guide mode, create recovery.config with one flag=value per line.
A small example is lr=0.001, batch=32 and wd=0 on separate lines. Use
recovery settings appropriate for your trained network. Leave out hidden
and final activation overrides and file paths. The driver supplies the
network, vectors, budget and seed. Use a short run to check the input
and read the stop reason before choosing a larger recovery budget.

Inputs and outputs
in=                  Network to shrink. The input is never overwritten.
out=                 Selected full-precision network, e.g. shrunk.bbnet.gz.
train=               Native unweighted TSV training vectors.
validate=            Fixed validation TSV. Reserve test data for a later run.
work=                New work directory, default out plus .work.
ow=f                 Output files and work directory must be fresh.
guide=f              Use guide=t for node folding followed by edge pruning.
trainerconfig=       Required for guide mode. Optional otherwise.
epochs=              Recovery budget per attempt. Default 800 with guide=t
                     and 20 otherwise. train.sh counts batch iterations.
maxrounds=100        Maximum attempts. See selection.tsv for the stop reason.
t=1                  Threads per recovery subprocess.
trainerheap=2g       Recovery heap, separate from the driver's -Xmx.
minedges=5           Minimum directional degree during edge pruning.
minedgefraction=.005 Also keep this fraction of the reference degree.
rate=.125            Fraction of live edges requested per edge cut.
seed=                Default 1, fixed for guide recovery. Default 101
                     otherwise, incremented for each recovery round.

Guide mode
The guide folds stuck nodes, folds low-variance hidden nodes, then cuts
hidden edges by weight magnitude. The output edges are protected. Degree
floors use the model accepted at the end of node folding. Each proposal
can pass without training at 1.0035 times its best accepted monitor MSE.
Otherwise recovery runs the full budget and takes its earliest best
checkpoint, with a default gate of 1.005 times that same monitor MSE.
A failed node recovery moves to edge pruning. A failed edge recovery
ends shrinking by default. A trainer execution failure exits with an error.

nodefraction=.15     Fraction of eligible hidden nodes for variance folding.
nodecount=0          A positive count overrides nodefraction.
edgebackoff=f        If true, halve the edge cut after a failed recovery
                     and retry from the last accepted network.
edgefloor=.03125     Smallest edge cut when edgebackoff=t. rate is at most .25.
recoverygate=1.005   Experimental recovery multiplier. The free gate is fixed.
proposalexports=f    Also export and measure rejected and unchanged proposals.

Optional paired inputs use in2=, out2=, train2= and validate2=.
trainerconfig2= defaults to trainerconfig=. A proposal advances only when
each member passes its own gate. Recovery uses RegressionTrainer with
native validation MSE. Guide mode preserves saved functions, live-zero
masks, normalization and clipping.

Guide outputs the last accepted full-precision network. The work directory
contains attempts.tsv, selection.tsv, accepted.tsv and an 18-bit sparse
export of each accepted network with its measured validation loss and size.
Any downstream application test runs separately.

Edge pruning without guide mode
trainertype=regressiontrainer  Use train for mixed hidden activations.
ranking=four         Rank by magnitude (half), source share, sink share and
                     activation flow (one sixth each). Also accepts magnitude.
flowsamples=400000   Take up to this many seeded training rows for flow ranking.
maxnodeloss=.5       Limit the drop in a node's current directional degree.
denseregression=.005 Maximum relative loss increase from the original network.
bestregression=.01   Maximum relative loss increase from the best sparse network.
                     A round must meet both limits once a sparse round passes.
metric=mse           Sum squared errors over outputs per row. With cost, use
                     (fpcost*FP+FN)/rows for a single binary output.
cutoff=.5            Fixed classification threshold for metric=cost.
fpcost=1             False-positive cost for metric=cost.
retainback=1         Select the penultimate passing network. Use 0 for the
                     last pass. Round zero is the original fallback.

The edge-only RegressionTrainer path requires uniform hidden activations,
uniform sigmoid, rslog or linear outputs, and no explicit normalization
or live zero weights. Every attempted round and trainer log stays in work.

Java options
-Xmx                 Driver memory, e.g. -Xmx2g.
-da                  Disable assertions.
HELP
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
	if [ -f "$DIR/bbtools.jar" ]; then CP="$DIR/bbtools.jar"; else CP="$DIR/current/"; fi
}

setEnv(){
	. "$DIR/javasetup.sh"
	. "$DIR/memdetect.sh"
	parseJavaArgs "--xmx=2000m" "--xms=64m" "--percent=10" "--mode=auto" "$@"
	setEnvironment
}

resolveSymlinks
setEnv "$@"
exec java $EA $EOOM $SIMD $XMX $XMS -cp "$CP" ml.ShrinkNN "bbtools=$DIR" "$@"
