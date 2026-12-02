#!/bin/bash
# Integer option errors: FastK says "-T 'x' argument is not an integer" and
# "Number of threads must be positive (0)"; mmkt prints the value as if it
# were the option ("-x is not an integer (Number of threads)") and drops the
# "(0)" (src/bin/mmkt/compat.rs:95-101 positive(), used for -k -T -M -t in
# every shim).
source "$(dirname "$0")/../common.sh"
both Tabex -tt t
both FastK -kx a.fa
both FastK -T0 a.fa
both Logex -Tx 'o=A' t
both Logex -T0 'o=A' t
