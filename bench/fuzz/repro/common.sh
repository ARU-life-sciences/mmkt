# sourced by the repro scripts: FastK and mmkt shims, a scratch dir with a
# small table t (k=5) made by FastK, and `both CMD ARGS...` to show each tool
here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
F=${FASTK_DIR:-/lustre/scratch122/tol/teams/blaxter/users/mb39/mmkt/ref/FASTK}
M=${MMKT_SHIM_DIR:-$here/../../bin}
scratch=$(mktemp -d "$PWD/repro.XXXX"); trap 'rm -rf "$scratch"' EXIT; cd "$scratch"
printf '>a\nacgtacgatcgatcgatgctagctagcatcgatcgactagcatcgatcgatcgatcgtagctagctagcatcgatcgac\n' > a.fa
$F/FastK -k5 -t1 -p -P. -Nt a.fa
both() {
  local prog=$1; shift
  echo "\$ $prog $*"
  local who exe rc
  for who in FastK mmkt; do
    exe=$F/$prog; [ $who = mmkt ] && exe=$M/$prog
    "$exe" "$@" > out.txt 2>&1; rc=$?
    printf '  %-6s %s [exit %s]\n' "$who:" "$(head -c 300 out.txt | sed -n l | tr '\n' ' ')" "$rc"
  done
}
