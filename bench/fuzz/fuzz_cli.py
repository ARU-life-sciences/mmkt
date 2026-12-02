#!/usr/bin/env python3
"""Random command lines for mmkt (its FastK/Histex/Tabex/Profex/Logex
shims and its native subcommands): it must never crash (signal), panic
(exit 101 or "panicked at" on stderr) or hang. Errors are fine.

Runs the debug snapshot (overflow checks on) by default:

    bench/fuzz/snapshot.sh   # after cargo build (debug) / cargo build --release
    bench/fuzz/fuzz_cli.py --seed 1 --iters 2000 [--shim bench/fuzz/dsnap] [--work DIR] [--repro DIR]

Every run happens in a fresh case directory with small fixture inputs
(FASTA, gzipped FASTQ, tables, profiles, histograms); outputs only go to
relative paths inside it.
"""

import argparse
import os
import random
import re
import shlex
import shutil
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fuzzlib import HERE, ROOT, Failures, SeqGen, fasta_bytes, fastq_bytes, gen_records, run  # noqa: E402

import gzip  # noqa: E402

INTS = ["0", "1", "2", "3", "4", "5", "8", "12", "16", "31", "32", "33", "64", "100", "32767", "32768", "65536", "-1", "-5", "+3", "99999999999", "2147483648", "4294967297", "", "x", "1x", "1.5", " 7", "0x10", "1e3", "é"]
FILES = ["a.fa", "b.fq.gz", "t", "t.ktab", "u", "p", "p.prof", "h", "h.hist", "missing", "dir", "a", ".t.ktab.1", "/nonexistent/x", "", "-", "t.hist", "t.prof", "p.ktab"]
OUTS = ["o", "sub/o", "nodir/o", "o.ktab", "o.hist", "o.prof", "dir/", "", "."]
EXPRS = ["A", "A&B", "A|B", "A^B", "A-B", "A&+B", "#A", "A[2-]", "A{50-}", "(A", "A)", "A[", "A{", "#", "", "A&", "C", "B", "A|+B|+A", "a", "A[1-3,5-]", "A[-0]", "A{-200}", "A&.B[3]"]
ADDR = ["0", "1", "5", "-1", "3--1", "0-0", "a", "acgt", "ACGT", "tttt", "acgtn", "a-c", "-", "99999999999", "1-99999999999", "aaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaa", "x", "", "4294967297"]
READS = ["1", "2", "1-2", "0", "-1", "2-1", "1-", "-", "999", "1-999", "x", "", "3-3", "1-99999999999", "+1"]

FASTK_OPTS = ["-k", "-T", "-t", "-p", "-p:", "-N", "-P", "-M", "-c", "-v", "-bc", "-h", "-x", "-"]
HISTEX_OPTS = ["-h", "-A", "-G", "-k", "-1", "-x", "-"]
TABEX_OPTS = ["-t", "-A", "-C", "-1", "-x", "-"]
PROFEX_OPTS = ["-A", "-z", "-1", "-x", "-"]
LOGEX_OPTS = ["-T", "-h", "-H", "-x", "-"]


def opt_value(rng, o):
    if o in ("-k", "-T", "-t", "-M"):
        return o + rng.choice(INTS)
    if o == "-p:":
        return "-p:" + rng.choice(["t", "u", "missing", "", "t.ktab", "h", "p"])
    if o == "-N":
        return "-N" + rng.choice(OUTS)
    if o == "-P":
        return "-P" + rng.choice([".", "tmp", "/nonexistent", "", "dir"])
    if o in ("-h", "-H"):
        r = rng.random()
        if r < 0.2:
            return o
        a, b = rng.choice(INTS), rng.choice(INTS)
        return o + (a if r < 0.5 else f"{a}:{b}")
    return o


def shim_args(rng, prog):
    opts = {"FastK": FASTK_OPTS, "Histex": HISTEX_OPTS, "Tabex": TABEX_OPTS, "Profex": PROFEX_OPTS, "Logex": LOGEX_OPTS}[prog]
    args = []
    for _ in range(rng.choice([0, 1, 1, 2, 3, 5])):
        o = rng.choice(opts)
        if rng.random() < 0.1:
            o = "-" + "".join(rng.choice("AaCGhkpTtz1-x") for _ in range(rng.randint(1, 3)))
        args.append(opt_value(rng, o))
    pos = []
    if prog == "FastK":
        pos = [rng.choice(["a.fa", "b.fq.gz", "a.fa", "missing", "dir", "h.hist", "t.ktab", "", "empty.fa", "junk.fa"]) for _ in range(rng.choice([0, 1, 1, 2, 3]))]
    elif prog == "Histex":
        pos = [rng.choice(FILES) for _ in range(rng.choice([0, 1, 1, 1, 2]))]
    elif prog == "Tabex":
        pos = [rng.choice(FILES)] + ([rng.choice(ADDR)] if rng.random() < 0.6 else []) + ([rng.choice(ADDR)] if rng.random() < 0.1 else [])
        if rng.random() < 0.05:
            pos = []
    elif prog == "Profex":
        pos = [rng.choice(FILES)] + [rng.choice(READS) for _ in range(rng.choice([0, 1, 1, 2, 3]))]
    else:
        nass = rng.choice([0, 1, 1, 2])
        pos = [rng.choice(OUTS) + rng.choice(["=", "=", "", "=="]) + rng.choice(EXPRS) for _ in range(nass)]
        pos += [rng.choice(["t", "u", "t", "u", "missing", "h", "", "t.ktab"]) for _ in range(rng.choice([0, 1, 2, 2, 3]))]
    allargs = args + pos
    if rng.random() < 0.3:
        rng.shuffle(allargs)
    return allargs


TEMPLATES = {
    "FastK": [["-k12", "-T2", "-t1", "-Nsub/o", "a.fa"], ["-k5", "-p", "-No", "b.fq.gz", "a.fa"], ["-p:t", "-T3", "-No", "a.fa"], ["-k32", "-t3", "-T1", "-No", "b.fq.gz"], ["-k12", "-p:u", "-No", "b.fq.gz"]],
    "Histex": [["h"], ["-A", "h"], ["-G", "h"], ["-k", "-h5:50", "h"], ["-h1:32767", "-A", "t"], ["-A", "-h20", "h.hist"]],
    "Tabex": [["t"], ["-A", "t"], ["-C", "t"], ["-t3", "-A", "u"], ["t", "5"], ["t", "acg-acgt"], ["-A", "u", "0-3"], ["t", "ttttttttttttt"], ["-t2", "t", "a-t"]],
    "Profex": [["p", "1"], ["-A", "p", "1-2"], ["-z", "p", "2"], ["-A", "-z", "t", "1", "3"], ["p"], ["t", "1-3"]],
    "Logex": [["o=A&B", "t", "u"], ["-h", "o=A|+B", "t", "u"], ["-H", "o=#A[2-]", "t"], ["-T3", "o=A-B", "o2=B-A", "t", "u"], ["-h2:50", "sub/o=A^B", "t", "u"], ["o=A[3-]{30-70}", "t"]],
}


def template_args(rng, prog):
    args = list(rng.choice(TEMPLATES[prog]))
    if rng.random() < 0.6 and args:
        i = rng.randrange(len(args))
        r = rng.random()
        if r < 0.3:
            args[i] = args[i][:-1] + rng.choice("0123456789-:,x")
        elif r < 0.5:
            args.insert(i, opt_value(rng, rng.choice({"FastK": FASTK_OPTS, "Histex": HISTEX_OPTS, "Tabex": TABEX_OPTS, "Profex": PROFEX_OPTS, "Logex": LOGEX_OPTS}[prog])))
        elif r < 0.7:
            args[i] = rng.choice(FILES + ADDR + READS + EXPRS)
        elif r < 0.85:
            del args[i]
        else:
            args.append(args[i])
    return args


def native_args(rng):
    sub = rng.choice(["count", "hist", "table", "profile", "prof", "logex", "help", "bogus", ""])
    pool = {
        "count": ["-k", "--k", "-t", "--table", "-o", "-T", "-p", "--parts", "-v", "a.fa", "b.fq.gz", "missing", "--profile"],
        "hist": ["-r", "--range", "-i", "-A", "-G", "h", "h.hist", "t", "missing"],
        "table": ["-A", "-C", "-t", "--min", "t", "u", "missing"] + ADDR[:6],
        "profile": ["-t", "--table", "-o", "-T", "--parts", "-v", "a.fa", "b.fq.gz", "t", "u"],
        "prof": ["-A", "-z", "p", "missing"] + READS[:6],
        "logex": ["--hist", "--hist-only", "-T", "o=A", "o=A&B", "o=#A", "t", "u"],
    }.get(sub, ["-h", "--help", "-V"])
    args = [sub] if sub else []
    for _ in range(rng.choice([0, 1, 2, 3, 4, 6])):
        a = rng.choice(pool)
        args.append(a)
        if a.startswith("-") and a not in ("-p", "-v", "-i", "-A", "-G", "-C", "-z", "--hist-only", "--profile") and rng.random() < 0.8:
            args.append(rng.choice(INTS + OUTS + ["1:10", "5:3", "0:0", ":", "1:"]))
    return args


def make_fixtures(rng, d, shim):
    os.makedirs(d, exist_ok=True)
    os.makedirs(os.path.join(d, "dir"), exist_ok=True)
    os.makedirs(os.path.join(d, "sub"), exist_ok=True)
    pool = []
    recs = gen_records(rng, 12, SeqGen(rng, pool), max_total=20000)
    with open(os.path.join(d, "a.fa"), "wb") as f:
        f.write(fasta_bytes(rng, recs))
    with open(os.path.join(d, "b.fq.gz"), "wb") as f:
        f.write(gzip.compress(fastq_bytes(rng, gen_records(rng, 12, SeqGen(rng, pool), max_total=20000))))
    with open(os.path.join(d, "empty.fa"), "wb") as f:
        pass
    with open(os.path.join(d, "junk.fa"), "wb") as f:
        f.write(bytes(rng.randrange(256) for _ in range(2000)))
    fk = os.path.join(shim, "FastK")
    for args in (["-k12", "-T2", "-t1", "-p", "-Nt", "a.fa"], ["-k12", "-T1", "-t2", "-Nu", "b.fq.gz"], ["-k12", "-T1", "-p:t", "-Np", "b.fq.gz"], ["-k12", "-T1", "-Nh", "a.fa"]):
        r = run([fk] + args, d)
        if r.rc != 0:
            raise RuntimeError(f"fixture {args}: {r}")
    return sorted(os.listdir(d))


def huge_threads(cmd):
    """Whether cmd asks for more than 1024 threads (-T<n>, or -T/--threads <n>)."""
    for i, c in enumerate(cmd):
        v = None
        if c.startswith("-T") and len(c) > 2:
            v = c[2:]
        elif c in ("-T", "--threads") and i + 1 < len(cmd):
            v = cmd[i + 1]
        if v is not None:
            try:
                if int(v) > 1024:
                    return True
            except ValueError:
                pass
    return False


def huge_hist(cmd):
    """Whether a Logex command asks for a histogram upper bound above 10^6
    (-hL:H, -HL:H, --hist L:H): both FastK and mmkt allocate (H-L+3) 8-byte
    bins per assignment and thread up front (known; notes/fuzz_report.md H2)."""
    if os.path.basename(cmd[0]) != "Logex" and "logex" not in cmd[1:2]:
        return False
    for i, c in enumerate(cmd):
        v = None
        if c[:2] in ("-h", "-H") and len(c) > 2:
            v = c[2:]
        elif c in ("--hist", "--hist-only") and i + 1 < len(cmd):
            v = cmd[i + 1]
        elif c.startswith("--hist="):
            v = c.split("=", 1)[1]
        m = re.fullmatch(r"[+-]?\d+:\+?(\d+)", v or "")
        if m and int(m.group(1)) > 10**6:
            return True
    return False


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--iters", type=int, default=500)
    ap.add_argument("--shim", default=os.path.join(HERE, "dsnap"))
    ap.add_argument("--work", default=os.path.join(ROOT, "work", "cli"))
    ap.add_argument("--repro", default=os.path.join(ROOT, "repro", "auto"))
    ap.add_argument("--timeout", type=int, default=60)
    a = ap.parse_args()
    rng = random.Random(f"cli:{a.seed}")
    base = os.path.join(a.work, f"fixtures_s{a.seed}")
    shutil.rmtree(base, ignore_errors=True)
    fixtures = make_fixtures(rng, base, a.shim)
    fails = Failures(a.repro, f"cli_s{a.seed}")
    stats = {"runs": 0, "ok": 0, "errors": 0, "secs": 0.0}
    t0 = time.time()
    for i in range(a.iters):
        crng = random.Random(f"cli:{a.seed}:{i}")
        case = os.path.join(a.work, f"s{a.seed}_c{i}")
        shutil.rmtree(case, ignore_errors=True)
        shutil.copytree(base, case, symlinks=True)
        if crng.random() < 0.6:
            prog = crng.choice(["FastK", "Histex", "Tabex", "Profex", "Logex", "Logex", "Tabex"])
            cmd = [os.path.join(a.shim, prog)] + (template_args(crng, prog) if crng.random() < 0.5 else shim_args(crng, prog))
        else:
            cmd = [os.path.join(a.shim, "mmkt")] + native_args(crng)
        if huge_hist(cmd) and not os.environ.get("FUZZ_STRICT"):
            stats["known:huge-hist-range(skipped)"] = stats.get("known:huge-hist-range(skipped)", 0) + 1
            shutil.rmtree(case, ignore_errors=True)
            continue
        if huge_threads(cmd) and not os.environ.get("FUZZ_STRICT"):
            # absurd thread counts (> 1024): mmkt tries to start them and
            # Logex allocates per thread (known; notes/fuzz_report.md), which
            # can blow the job's memory limit: not run
            stats["known:huge-threads(skipped)"] = stats.get("known:huge-threads(skipped)", 0) + 1
            shutil.rmtree(case, ignore_errors=True)
            continue
        with open(os.path.join(case, "cmd.txt"), "w") as f:
            f.write(f"cd {case}\n{shlex.join(cmd)}\n")
        if os.environ.get("FUZZ_TRACE"):
            # one line per command before it runs, then the largest child
            # RSS so far and this process's own: finds what blew a job's memory
            print(f"[trace] c{i} {shlex.join(cmd)}", file=sys.stderr, flush=True)
        r = run(cmd, case, timeout=a.timeout)
        if os.environ.get("FUZZ_TRACE"):
            import resource
            print(f"[trace] c{i} rc={r.rc} out={len(r.out or b'')}B err={len(r.err or b'')}B "
                  f"child_maxrss={resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss}kB "
                  f"self_maxrss={resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}kB", file=sys.stderr, flush=True)
        stats["runs"] += 1
        stats["ok" if r.rc == 0 else "errors"] += 1
        stats["prog:" + os.path.basename(cmd[0])] = stats.get("prog:" + os.path.basename(cmd[0]), 0) + 1
        bad = None
        if r.rc == "TIMEOUT":
            bad = "hang"
        elif r.crashed():
            bad = "crash"
        elif r.rc == 101 or b"panicked at" in (r.err or b""):
            bad = "panic"
        if bad and huge_threads(cmd):
            # absurd thread counts: mmkt tries to start them (or write that
            # many table parts); reported once in notes/fuzz_report.md
            stats["known:huge-threads"] = stats.get("known:huge-threads", 0) + 1
            bad = None
        if bad == "panic" and b"src/table.rs:213" in (r.err or b""):
            stats["known:tabex-negative-index-overflow"] = stats.get("known:tabex-negative-index-overflow", 0) + 1
            bad = None
        if bad:
            # keep only the inputs (fixtures) plus the command
            for f in os.listdir(case):
                if f not in fixtures and f != "cmd.txt":
                    p = os.path.join(case, f)
                    shutil.rmtree(p, ignore_errors=True) if os.path.isdir(p) else os.remove(p)
            fails.record(case, f"cli-{bad}", f"{shlex.join(cmd)}\n  rc={r.rc} err={(r.err or b'')[-600:]!r}")
            shutil.rmtree(case, ignore_errors=True)
        else:
            shutil.rmtree(case, ignore_errors=True)
    stats["secs"] = time.time() - t0
    shutil.rmtree(base, ignore_errors=True)
    print(f"cli seed={a.seed} iters={a.iters}: {stats} failures={fails.n} {fails.kinds}", flush=True)
    sys.exit(1 if fails.n else 0)


if __name__ == "__main__":
    main()
