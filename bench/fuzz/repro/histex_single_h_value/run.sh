#!/bin/bash
# Histex -h<N> with a single value: FastK checks it is in 1..32767 ("Histogram
# count N is out of range"); mmkt accepts 40000 and reports others as
# "Histogram range is invalid" (src/bin/mmkt/compat.rs:195-208).
source "$(dirname "$0")/../common.sh"
both Histex -h40000 t
both Histex -h0 t
both Histex -h-3 t
