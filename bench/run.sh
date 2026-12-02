#!/bin/bash
# Timing runs of FastK and mmkt on one input, for a quiet LSF node.
#
#   [OPTS="-t1"] bench/run.sh OUTDIR INPUT K "THREADS..." REPS [VARIANT...]
#
# Both tools get the same FastK command line: -kK $OPTS -TT -NPREFIX INPUT
# (mmkt through its FastK personality). OPTS is e.g. "-t1" (default), "-p",
# "-p:TABLE". A VARIANT is `label` or `label:VAR=value,VAR=value`
# (environment for mmkt); `fastk` runs the reference FastK. Default: fastk mmkt.
# MMKT_BIN=path uses that mmkt binary instead of target/release/mmkt.
# Prints one TSV line per run: tool input k threads rep wall user sys
# maxrss_kb check, where check compares the .hist (and the Profex -z text of
# profiles) with FastK's.
set -euo pipefail
out=$1 input=$2 k=$3 threads=$4 reps=$5
shift 5
variants=("$@")
[ ${#variants[@]} -eq 0 ] && variants=(fastk mmkt)
OPTS=${OPTS:--t1}
here=$(cd "$(dirname "$0")/.." && pwd)
mkdir -p "$out/mm"
export TMPDIR=${TMPDIR:-/tmp}
# snapshots, so rebuilding during the job changes nothing (MMKT_BIN: a
# binary frozen earlier, for jobs that may start after more rebuilds)
cp "${MMKT_BIN:-$here/target/release/mmkt}" "$out/mm/mmkt.bin"
ln -sf mmkt.bin "$out/mm/FastK"
cp "$here/ref/FASTK/FastK" "$out/FastK.bin"
cp "$here/ref/FASTK/Profex" "$out/Profex.bin"
name=$(basename "$input"); name=${name%%.*}
tag=$(echo "$OPTS" | tr -dc 'a-zA-Z0-9')

check() { # what a run produced, for comparison
  [ -f "$1.hist" ] && md5sum < "$1.hist" | cut -c1-8
  [ -f "$1.prof" ] && "$out/Profex.bin" -z "$1" | md5sum | cut -c1-8
  return 0
}

echo "# $(hostname) $(lscpu | sed -n 's/^Model name: *//p') load $(cut -d' ' -f1-3 /proc/loadavg) OPTS=$OPTS"
printf 'tool\tinput\tk\tthreads\trep\twall\tuser\tsys\tmaxrss_kb\tcheck\n'
for T in $threads; do
  for rep in $(seq 1 "$reps"); do
    ref=""
    for v in "${variants[@]}"; do
      label=${v%%:*}
      envs=(); [[ $v == *:* ]] && IFS=, read -ra envs <<< "${v#*:}"
      p=$out/${label}_${name}_${tag}_k${k}_T$T
      bin=$out/mm/FastK; [ "$label" = fastk ] && bin=$out/FastK.bin
      # shellcheck disable=SC2086
      cmd=(env "${envs[@]}" "$bin" -k"$k" $OPTS -T"$T" -P"$TMPDIR" -N"$p" "$input")
      /usr/bin/time -f '%e\t%U\t%S\t%M' "${cmd[@]}" > /dev/null 2> "$p.err" || true
      t=$(tail -1 "$p.err")
      c=$(check "$p" | tr '\n' ' ')
      if [ "$label" = fastk ]; then ref=$c; same=ref; elif [ "$c" = "$ref" ]; then same=same; else same="DIFF($c vs $ref)"; fi
      # outputs are big: keep them only with KEEP=1
      [ "${KEEP:-0}" = 1 ] || rm -f "$p.ktab" "$p.prof" "$(dirname "$p")/.$(basename "$p")".{ktab,pidx,prof}.*
      printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$label" "$name" "$k" "$T" "$rep" "$t" "$same"
    done
  done
done
