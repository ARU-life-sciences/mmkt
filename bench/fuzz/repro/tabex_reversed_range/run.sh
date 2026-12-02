#!/bin/bash
# An address range whose end lies before its start: FastK prints the header
# and no k-mers (bidx > eidx; "Nothing found" only when bidx == eidx); mmkt
# prints "Nothing found" (src/table.rs:144 uses >=). A negative end index
# (e.g. 3--2) is cast to u64 in src/table.rs:213, so mmkt lists 3..end; the
# debug build panics on 3--1 (attempt to add with overflow).
source "$(dirname "$0")/../common.sh"
both Tabex t 5-3
both Tabex t 3-acg
both Tabex -A t 5-3
both Tabex t 3--1
both Tabex t 3--2
D=$here/../bench/fuzz/dsnap; [ -x $D/Tabex ] && { echo "\$ (debug build) Tabex t 3--1"; $D/Tabex t 3--1 2>&1 | head -2; }
