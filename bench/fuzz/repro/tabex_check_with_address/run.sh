#!/bin/bash
# FastK's Tabex -C accepts an address range (checks that part); mmkt refuses
# it (src/bin/mmkt/compat.rs:268, `pos.len() > 1`).
source "$(dirname "$0")/../common.sh"
both Tabex -C t 3-10
both Tabex -C t acg
