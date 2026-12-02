#!/bin/bash
# Logex -h/-H option errors: FastK's messages start with a blank line ("\n");
# mmkt's do not.
source "$(dirname "$0")/../common.sh"
both Logex -hx 'o=A' t
both Logex -h0 'o=A' t
both Logex -h3:2 'o=A' t
