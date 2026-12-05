#!/usr/bin/env python3
"""mmkt against a naive Python model, on inputs FastK itself mishandles
(so it cannot be the reference): no final newline, CRLF line ends, FASTQ
with `+name` separators and `@` quality lines, empty FASTA records with no
sequence line, inputs with no valid k-mer (all-N, short reads, empty
files), mixed FASTA/FASTQ and gz/plain inputs, many gz files at -T4, and
leading blank lines.

Checks: the .hist bytes (built from a dict counter), the table (FastK's
Tabex -A on mmkt's .ktab, also with -t cuts), the profiles (FastK's Profex
-A on mmkt's .prof, for -p and for -p:TABLE against another mmkt table),
and that mmkt's own Histex/Tabex/Profex print what FastK's print on the
same files.

    bench/fuzz/fuzz_naive.py --seed 1 --iters 200 [--work DIR] [--repro DIR]
"""

import argparse
import gzip
import os
import random
import shlex
import shutil
import struct
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fuzzlib import (  # noqa: E402
    ROOT,
    Failures,
    SeqGen,
    canon_kmers,
    fk,
    gen_records,
    mk,
    naive_counts,
    naive_profiles_A,
    naive_tabex_A,
    rand_acgt,
    random_k,
    run,
)


def hostile_bytes(rng, recs, fmt, k):
    """Serialises records with the quirks FastK mishandles."""
    crlf = rng.random() < 0.3
    nl = b"\r\n" if crlf else b"\n"
    out = bytearray()
    if rng.random() < 0.1:
        out += nl * rng.randint(1, 3)  # leading blank lines
    if fmt == "fq":
        plus_name = rng.random() < 0.5
        for i, s in enumerate(recs):
            q = bytes(rng.choice(b"@ABCDEFGHIJ!#5?") for _ in range(len(s)))
            if q and rng.random() < 0.5:
                q = b"@" + q[1:]
            out += b"@r%d len=%d" % (i, len(s)) + nl + s + nl + (b"+r%d len=%d" % (i, len(s)) if plus_name else b"+") + nl + q + nl
    else:
        width = rng.choice([0, 60, 7, 1])
        for i, s in enumerate(recs):
            out += b">r%d" % i + nl
            if not s:
                if rng.random() < 0.5:
                    out += nl  # else no sequence line at all
                continue
            step = width or len(s)
            for j in range(0, len(s), step):
                out += s[j : j + step] + nl
    if rng.random() < 0.4 and out.endswith(nl) and not out.endswith(nl + nl):
        # no final newline (only when that leaves the last line non-empty,
        # else an empty FASTQ quality line would go missing)
        out = out[: -len(nl)]
    return bytes(out)


def gen_hostile_records(rng, k, pool):
    r = rng.random()
    gen = SeqGen(rng, pool, junk=True)
    if r < 0.08:
        return []  # empty file
    if r < 0.2:
        # no valid k-mer anywhere
        return [rng.choice([b"N" * rng.randint(0, 300), rand_acgt(rng, rng.randint(0, k - 1), "mixed"), b""]) for _ in range(rng.randint(1, 20))]
    recs = gen_records(rng, k, gen, max_total=rng.choice([5000, 50000, 200000]))
    if rng.random() < 0.3:
        for _ in range(rng.randint(1, 10)):
            recs.insert(rng.randint(0, len(recs)), b"")
    return recs


def expected_hist(d, k):
    h = [0] * 32768
    clipped = 0
    for c in d.values():
        if c >= 32767:
            h[32767] += 1
            clipped += c
        else:
            h[c] += 1
    return struct.pack("<iiiqq", k, 1, 32767, h[1], clipped) + struct.pack("<32767q", *h[1:])


def write_file(path, data, gz):
    with open(path, "wb") as f:
        f.write(gzip.compress(data, compresslevel=1) if gz else data)


def one_case(seed, i, work, fails, stats):
    rng = random.Random(f"naive:{seed}:{i}")
    case = os.path.join(work, f"s{seed}_c{i}")
    shutil.rmtree(case, ignore_errors=True)
    os.makedirs(case)
    k = random_k(rng)
    T = rng.choice([1, 2, 4, 4, 8, 16])
    nfiles = rng.choice([1, 1, 2, 3, 5, 6])
    pool = []
    files, names, seqs = [], [], []
    for j in range(nfiles):
        recs = gen_hostile_records(rng, k, pool)
        fmt = rng.choice(["fa", "fq"])
        gz = rng.random() < (0.8 if nfiles >= 5 else 0.3)
        name = f"in{j}." + rng.choice(["fa", "fq", "fasta", "txt", "seq"]) + (".gz" if gz else "")
        write_file(os.path.join(case, name), hostile_bytes(rng, recs, fmt, k), gz)
        names.append(name)
        seqs.extend(recs)
    cut = rng.choice([1, 1, 1, 2, 3, 100])
    prof = rng.random() < 0.6
    out = os.path.join(case, "x")
    cmd = [mk("FastK"), f"-k{k}", f"-T{T}", f"-t{cut}"] + (["-p"] if prof else []) + ["-N" + out] + names
    with open(os.path.join(case, "cmd.txt"), "w") as f:
        f.write(f"cd {case}\n{shlex.join(cmd)}\n")
    t0 = time.time()
    r = run(cmd, case)
    stats["cases"] += 1
    problems = []
    if r.rc != 0:
        fails.record(case, "mmkt-failed", f"{shlex.join(cmd)}: {r}")
        return
    d = naive_counts(seqs, k)
    hist = open(out + ".hist", "rb").read()
    if hist != expected_hist(d, k):
        problems.append(("naive-hist", f"{shlex.join(cmd)}: .hist differs from the naive counts ({len(d)} distinct)"))
    want = naive_tabex_A(d, k, cut)
    got = run([fk("Tabex"), "-A", out], case)
    if not want:
        if got.out not in (b"", b"\nNothing found in range given !\n"):
            problems.append(("naive-table", f"{shlex.join(cmd)}: table should be empty, FastK's Tabex says {got}"))
    elif got.out != want:
        problems.append(("naive-table", f"{shlex.join(cmd)}: Tabex -A differs from naive ({len(want)} vs {len(got.out)} bytes)"))
    mine = run([mk("Tabex"), "-A", out], case)
    if mine.out != (want or b""):
        problems.append(("naive-table-mmkt-tabex", f"mmkt Tabex -A differs from naive: {mine}"))
    for a in (["-A"], ["-A", "-k"], ["-h1:32767", "-A"], []):
        x, y = run([fk("Histex")] + a + [out], case), run([mk("Histex")] + a + [out], case)
        if (x.rc, x.out) != (y.rc, y.out):
            problems.append(("naive-histex", f"Histex {a}: FastK {x} mmkt {y}"))
    if prof:
        want = naive_profiles_A(seqs, k, lambda x: d.get(x, 0))
        got = run([fk("Profex"), "-A", out], case)
        mine = run([mk("Profex"), "-A", out], case)
        if not seqs:
            pass  # FK-25: FastK's Profex fails on 0 reads
        elif got.out != want:
            problems.append(("naive-prof", f"{shlex.join(cmd)}: FastK Profex -A on mmkt's profiles differs from naive"))
        if seqs and mine.out != want:
            problems.append(("naive-prof-mmkt-profex", f"{shlex.join(cmd)}: mmkt Profex -A differs from naive"))
    # relative profiles of this input against the table just made
    if rng.random() < 0.5:
        rel = os.path.join(case, "rel")
        rcmd = [mk("FastK"), f"-T{rng.choice([1, 3, 8])}", f"-p:{out}"] + (["-k%d" % k] if rng.random() < 0.5 else []) + ["-N" + rel] + names
        rr = run(rcmd, case)
        if rr.rc != 0:
            problems.append(("naive-rel-failed", f"{shlex.join(rcmd)}: {rr}"))
        elif seqs:
            want = naive_profiles_A(seqs, k, lambda x: d.get(x, 0) if min(d.get(x, 0), 32767) >= cut else 0)
            got = run([mk("Profex"), "-A", rel], case)
            if got.out != want:
                problems.append(("naive-rel", f"{shlex.join(rcmd)}: relative profiles differ from naive"))
            stats["rel"] += 1
    stats["secs"] += time.time() - t0
    if problems:
        seen = set()
        for kind, det in problems:
            if kind not in seen:
                fails.record(case, kind, det)
                seen.add(kind)
    elif not os.environ.get("FUZZ_KEEP"):
        shutil.rmtree(case, ignore_errors=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--iters", type=int, default=50)
    ap.add_argument("--start", type=int, default=0)
    ap.add_argument("--work", default=os.path.join(ROOT, "work", "naive"))
    ap.add_argument("--repro", default=os.path.join(ROOT, "repro", "auto"))
    a = ap.parse_args()
    os.makedirs(a.work, exist_ok=True)
    fails = Failures(a.repro, f"naive_s{a.seed}")
    stats = {"cases": 0, "rel": 0, "secs": 0.0}
    for i in range(a.start, a.start + a.iters):
        try:
            one_case(a.seed, i, a.work, fails, stats)
        except Exception as e:
            fails.record(os.path.join(a.work, f"s{a.seed}_c{i}"), "harness-error", repr(e), keep=False)
    print(f"naive seed={a.seed} iters={a.iters}: {stats} failures={fails.n} {fails.kinds}", flush=True)
    sys.exit(1 if fails.n else 0)


if __name__ == "__main__":
    main()
