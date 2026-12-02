#!/bin/bash
# Bytes other than printable ASCII inside sequence lines (space, tab, \v, \f,
# \r mid-line, NUL, other control bytes, >= 0x80): FastK treats each as a
# non-base (k-mers spanning it are not counted; it takes a profile position,
# with count 0). mmkt drops them silently (mmft 0.6.2's is_base skips every
# byte outside '!'..='~'; src/seqs.rs reads rec.bases()), joining the bases
# either side: extra k-mers, and profiles shorter than FastK's.
# A whitespace-only line inside a record is also dropped entirely.
# Not one of PLAN.md's deliberate differences (FK-19 says only that bytes
# >= 0x80 index FastK's tables with a negative index).
source "$(dirname "$0")/../common.sh"
for sep in ' ' '\t' '\v' '\x00' '\x01' '\xc3\xa9'; do
  printf ">a\nacgttgcaagacgt${sep}acgtacgttgcaag\n" > s.fa
  $F/FastK -k5 -T1 -t1 -p -P. -Nf s.fa; $M/FastK -k5 -T1 -t1 -p -Nm s.fa
  echo "separator '$sep':"
  echo "  FastK: $($F/Profex -A f | tail -n +2 | tr '\n' ' ')  ($($F/Tabex -A f | awk "{s+=\$2} END{print s}") k-mer instances)"
  echo "  mmkt:  $($F/Profex -A m | tail -n +2 | tr '\n' ' ')  ($($F/Tabex -A m | awk "{s+=\$2} END{print s}") k-mer instances)"
done
