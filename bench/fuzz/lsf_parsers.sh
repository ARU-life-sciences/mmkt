#!/bin/bash
# Runs the parser robustness harness in an LSF job (or array element) with
# node-local scratch; build it first with
#   cargo build --profile fuzz --example fuzz_parsers
#
#   bq -a 1-16 -m 2G -t 4h -J fuzz_parsers -- bench/fuzz/lsf_parsers.sh 100 300000
#   (base seed, iterations; seed = base + $LSB_JOBINDEX; extra args pass through, e.g. --only ktab)
set -uo pipefail
here=$(cd "$(dirname "$0")" && pwd)
root=$(cd "$here/../.." && pwd)
base=$1 iters=$2
shift 2
seed=$((base + ${LSB_JOBINDEX:-0}))
export TMPDIR=/tmp
work=$(mktemp -d /tmp/mmkt-fuzz-parsers-$seed.XXXXXX)
trap 'rm -rf "$work"' EXIT
bin=$work/fuzz_parsers
cp "$root/target/fuzz/examples/fuzz_parsers" "$bin"
echo "# $(hostname) seed=$seed iters=$iters $(date)"
"$bin" --seed "$seed" --iters "$iters" --dir "$work" --repro "$root/repro/parsers" "$@"
