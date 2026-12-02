#!/usr/bin/env python3
"""Seeded inputs for bench/fuzz/stress.sh.

    gen_stress.py genome OUT.fa LEN SEED          random genome with repeats (one record)
    gen_stress.py reads GENOME.fa OUT.fq[.gz] N SEED [NPARTS]
                                                  N reads of 30-150 bp from both strands,
                                                  1% substitutions, some N; NPARTS > 1 writes
                                                  OUT.1.fq.gz .. OUT.NPARTS.fq.gz instead
    gen_stress.py homo OUT.fa LEN UNIT            one record of UNIT repeated to LEN bases
    gen_stress.py random OUT.fa LEN SEED          uniform random bases (nearly all k-mers distinct)
"""

import gzip
import sys

import numpy as np

ACGT = np.frombuffer(b"acgt", dtype=np.uint8)
COMP = bytes.maketrans(b"acgtn", b"tgcan")


def write_fasta(path, seq, width=80):
    with open(path, "wb") as f:
        f.write(b">s\n")
        for i in range(0, len(seq), 1 << 20):
            chunk = seq[i : i + (1 << 20)]
            f.write(b"\n".join(chunk[j : j + width] for j in range(0, len(chunk), width)))
            f.write(b"\n")


def genome(out, n, seed):
    rng = np.random.default_rng(seed)
    g = ACGT[rng.integers(0, 4, n)]
    # paste repeats: 2% of the genome in copies of 1-10 kb segments
    done = 0
    while done < n // 50:
        L = int(rng.integers(1000, 10000))
        a, b = rng.integers(0, n - L, 2)
        g[b : b + L] = g[a : a + L]
        done += L
    write_fasta(out, g.tobytes())


def read_fasta(path):
    with open(path, "rb") as f:
        return b"".join(ln.strip() for ln in f if not ln.startswith(b">"))


def reads(gpath, out, n, seed, nparts=1):
    g = np.frombuffer(read_fasta(gpath), dtype=np.uint8)
    rng = np.random.default_rng(seed)
    opener = gzip.open if out.endswith(".gz") or nparts > 1 else open
    if nparts > 1:
        stem = out[: -len(".fq.gz")] if out.endswith(".fq.gz") else out
        outs = [gzip.open(f"{stem}.{p + 1}.fq.gz", "wb", compresslevel=1) for p in range(nparts)]
    else:
        outs = [opener(out, "wb", **({"compresslevel": 1} if opener is gzip.open else {}))]
    block = 100_000
    i = 0
    while i < n:
        m = min(block, n - i)
        lens = rng.integers(30, 151, m)
        starts = rng.integers(0, len(g) - 151, m)
        rc = rng.random(m) < 0.5
        buf = []
        for j in range(m):
            s = g[starts[j] : starts[j] + lens[j]].copy()
            e = rng.random(lens[j]) < 0.01
            if e.any():
                s[e] = ACGT[rng.integers(0, 4, int(e.sum()))]
            if rng.random() < 0.002:
                s[rng.integers(0, lens[j])] = ord("N")
            b = s.tobytes()
            if rc[j]:
                b = b.translate(COMP)[::-1]
            buf.append(b"@r%d\n%s\n+\n%s\n" % (i + j, b, b"I" * len(b)))
        outs[(i // block) % len(outs)].write(b"".join(buf))
        i += m
    for f in outs:
        f.close()


def homo(out, n, unit):
    u = unit.encode()
    write_fasta(out, (u * (n // len(u) + 1))[:n])


def random_seq(out, n, seed):
    rng = np.random.default_rng(seed)
    write_fasta(out, ACGT[rng.integers(0, 4, n)].tobytes())


def main():
    cmd = sys.argv[1]
    a = sys.argv[2:]
    if cmd == "genome":
        genome(a[0], int(float(a[1])), int(a[2]))
    elif cmd == "reads":
        reads(a[0], a[1], int(float(a[2])), int(a[3]), int(a[4]) if len(a) > 4 else 1)
    elif cmd == "homo":
        homo(a[0], int(float(a[1])), a[2])
    elif cmd == "random":
        random_seq(a[0], int(float(a[1])), int(a[2]))
    else:
        sys.exit(__doc__)


if __name__ == "__main__":
    main()
