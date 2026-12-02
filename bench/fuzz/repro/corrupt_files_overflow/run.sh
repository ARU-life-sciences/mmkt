#!/bin/bash
# Corrupted headers/counts that overflow integer arithmetic. The debug build
# (overflow checks on) panics; the release build wraps silently, as FastK's C
# does, so these only matter for debug builds and library users with
# overflow checks. Each prints the debug build's first panic line and the
# release exit status. Fixes for all of them (wrapping or u128 checks):
# bench/fuzz/patches/robustness.diff.
source "$(dirname "$0")/../common.sh"
D=$here/../bench/fuzz/dsnap
show() { local tool=$1; shift
  echo "\$ $tool $*"
  echo "  debug:   $($D/$tool "$@" 2>&1 >/dev/null | grep -m1 -A1 panicked | tail -1)"
  $M/$tool "$@" >/dev/null 2>&1; echo "  release: exit $?"
}
# 1. a histogram bin of 2^62 k-mers: Histex -k multiplies by the count (src/hist.rs:197)
cp t.hist h.hist; python3 -c "
import struct; d=bytearray(open('h.hist','rb').read()); d[28+8*1:28+8*2]=struct.pack('<q',1<<62); open('h.hist','wb').write(d)"
show Histex -k h
# 2. two bins near i64::MAX: the totals overflow (sum in src/hist.rs distinct()/histex)
cp t.hist h2.hist; python3 -c "
import struct; d=bytearray(open('h2.hist','rb').read()); d[28:44]=struct.pack('<qq',(1<<63)-1,(1<<63)-1); open('h2.hist','wb').write(d)"
show Histex h2
# 3. a profile index whose read count is 2^61 + n: 8*n overflows (src/profile.rs:470)
cp t.prof q.prof; cp .t.prof.1 .q.prof.1; python3 -c "
import struct; d=bytearray(open('.t.pidx.1','rb').read()); n=struct.unpack('<q',d[12:20])[0]; d[12:20]=struct.pack('<q',(1<<61)+n); open('.q.pidx.1','wb').write(d)"
show Profex -A q 1
# 4. a table part claiming -1 entries: n*ebyte overflows (src/fastk/ktab.rs:101)
cp t.ktab u.ktab; for p in .t.ktab.*; do cp $p .u.ktab.${p##*.}; done; python3 -c "
import struct; d=bytearray(open('.t.ktab.1','rb').read()); d[4:12]=struct.pack('<q',-1); open('.u.ktab.1','wb').write(d)"
show Tabex -A u
