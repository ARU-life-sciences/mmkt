#!/bin/bash
# Profex with a bad read argument after good ones: FastK prints the good
# reads' profiles, then the error; mmkt validates all arguments first and
# prints only the error (src/bin/mmkt/compat.rs:284-310).
source "$(dirname "$0")/../common.sh"
both Profex t 1 0
both Profex -A t 1 5-3
