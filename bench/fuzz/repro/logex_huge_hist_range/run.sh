#!/bin/bash
# Logex -hL:H takes any upper bound and allocates (H-L+3) 8-byte bins per
# assignment per thread before reading anything. Both tools need the same
# memory (-h1:10000000 at -T4 with 2 assignments: FastK 627 MB, mmkt 705 MB,
# an 80 MB .hist each); when the allocation fails FastK reports
# "Out of memory (Allocating histogram)" (then segfaults, its own bug) and
# mmkt aborts with "memory allocation of N bytes failed" (SIGABRT, exit 134).
# Run under a 4 GB address-space limit so nothing large is really allocated.
source "$(dirname "$0")/../common.sh"
ulimit -v 4000000
both Logex -T4 -h1:100000000 'o=A' 'p=A|+A' t
both Logex -T1 -h3:2147483647 'o=A' t
both Logex -T1 -h3:4294967298 'o=A' t    # FastK reads 4294967298 as 2 (int)
