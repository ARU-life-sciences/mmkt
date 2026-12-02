#!/bin/bash
# Runs one fuzzer in an LSF job (or array element) with node-local scratch.
#
#   bq -a 1-8 -m 8G -t 4h -J fuzz_count -- bench/fuzz/lsf_run.sh count 1000 250
#   (fuzzer, base seed, iterations; seed = base + $LSB_JOBINDEX)
#
# Uses the binary snapshot in bench/fuzz/snap (make it with
# bench/fuzz/snapshot.sh) so rebuilding during the job changes nothing.
set -uo pipefail
here=$(cd "$(dirname "$0")" && pwd)
fuzzer=$1 base=$2 iters=$3
shift 3
seed=$((base + ${LSB_JOBINDEX:-0}))
export TMPDIR=/tmp
export MMKT_SHIM_DIR=${MMKT_SHIM_DIR:-$here/snap}
work=$(mktemp -d /tmp/mmkt-fuzz-$fuzzer-$seed.XXXXXX)
trap 'rm -rf "$work"' EXIT
echo "# $(hostname) seed=$seed iters=$iters shim=$MMKT_SHIM_DIR $(date)"
python3 "$here/fuzz_$fuzzer.py" --seed "$seed" --iters "$iters" --work "$work" --repro "$here/../../repro/auto" "$@"
