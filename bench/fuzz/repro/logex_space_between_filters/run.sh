#!/bin/bash
# FastK's Logex rejects whitespace between two consecutive filters; mmkt accepts
# them (src/logex.rs:253 skips spaces inside the filter loop). Fix:
# bench/fuzz/patches/logex_filter_space.diff
source "$(dirname "$0")/../common.sh"
both Logex -H 'm=A[1-] [2-]' t
both Logex -H 'm=(A[1-] {20-})' t
both Logex -H 'm=A [1-][2-]' t   # (space before the first filter is fine in both)
