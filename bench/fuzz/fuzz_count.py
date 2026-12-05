#!/usr/bin/env python3
"""Differential fuzzing of mmkt (run as FastK/Histex/Tabex/Profex) against
FastK on random FASTA/FASTQ inputs.

Every case: random k (5..64), -T (1..8), -t[N], -p or -p:TABLE; random
inputs (plain or gz FASTA/FASTQ, 1-3 files) that FastK reads correctly.
Checks .hist bytes; .ktab stub bytes, part bytes at -T1, the entries at
-T>1; and Histex/Tabex/Profex text with random options, ranges and
addresses, each tool on both tools' files (FastK's text on FastK's files is
the reference).

    bench/fuzz/fuzz_count.py --seed 1 --iters 200 [--work DIR] [--repro DIR]

Exit status 1 if any case failed. Passing cases are deleted; failing
cases' inputs and commands are copied to --repro and logged in
<repro>/count_failures.log.
"""

import argparse
import os
import random
import shlex
import shutil
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fuzzlib import ROOT, Failures, SeqGen, fk, gen_records, mk, naive_counts, naive_profiles_A, random_k, run, unprog, write_inputs  # noqa: E402

NOTHING = b"\nNothing found in range given !\n"


def pick_range(rng):
    vals = [1, 2, 3, 4, 5, 7, 10, 20, 100, 999, 1000, 1001, 32766, 32767, 32768, 40000]
    r = rng.random()
    if r < 0.05:
        return rng.choice(["-h0", "-h-3", "-h5:3", "-h", "-h:5", "-h3:", "-h3x", "-h40000", "-h0:4", "-h2:2"])
    if r < 0.4:
        return "-h%d" % rng.choice(vals)
    lo, hi = rng.choice(vals), rng.choice(vals)
    if lo > hi and rng.random() < 0.8:
        lo, hi = hi, lo
    return "-h%d:%d" % (lo, hi)


def histex_args(rng):
    a = rng.choice([[], ["-A"], ["-k"], ["-G"], ["-A", "-k"], ["-kA"], ["-G", "-k"], ["-AG"]])
    if rng.random() < 0.6:
        a = a + [pick_range(rng)]
    rng.shuffle(a)
    return a


def tabex_args(rng, kmers, n, k):
    style = rng.choice([[], ["-A"], ["-A"], ["-C"]])
    cut = []
    if style != ["-C"] and rng.random() < 0.3:
        cut = ["-t%d" % rng.choice([1, 2, 3, 5, 100, 32767])]

    def addr():
        r = rng.random()
        if r < 0.35:
            return str(rng.randint(0, max(n + 1, 0)))
        if r < 0.75 and kmers:
            x = rng.choice(kmers)
            x = x[: rng.randint(0, k)]
            if rng.random() < 0.3:
                x = x.upper()
            return x
        if r < 0.9:
            return "".join(rng.choice("acgt") for _ in range(rng.randint(0, k)))
        return rng.choice(["", "acgn", "12x", "+3", " 4", "t" * k, "a" * (k + 1), str(n), "a", "tt"])

    pos = []
    if style != ["-C"] and rng.random() < 0.7:
        pos = [addr() if rng.random() < 0.4 else addr() + "-" + addr()]
        if pos[0].startswith("-") and not os.environ.get("FUZZ_STRICT"):
            pos = ["0" + pos[0]]  # a leading '-' makes it an option (BUG-E1)
    return style + cut, pos


def profex_args(rng, nreads):
    style = rng.choice([[], ["-A"], ["-z"], ["-A", "-z"], ["-zA"]])
    reads = []
    if nreads and rng.random() < 0.8:
        for _ in range(rng.randint(1, 3)):
            r = rng.random()
            a = rng.randint(1, nreads)
            if r < 0.4:
                reads.append(str(a))
            elif r < 0.7:
                reads.append("%d-%d" % (a, min(nreads, a + rng.randint(0, 5))))
            elif r < 0.9:
                reads.append("%d-#" % max(a, nreads - 3))
            else:
                reads.append(rng.choice(["0", str(nreads + 1), "3-1", "x", "1-x", "-2"]))
    # keep text output bounded for long reads: report style prints every position
    return style, reads


def same_text(ref, got, args, tool, is_mmkt=True):
    """Whether `got` matches the FastK reference, allowing documented
    differences. Returns None if it does, else a description."""
    if got.crashed():
        return f"crash/timeout rc={got.rc} err={got.err[-300:]!r}"
    exp_out = ref.out
    if is_mmkt and tool == "Tabex" and "-A" in "".join(args) and ref.out == NOTHING:
        exp_out = b""  # FK-16: -A on an empty range prints nothing to stdout
    if (ref.rc == 0) != (got.rc == 0):
        return f"exit {ref.rc} vs {got.rc}; FastK err={ref.err[:200]!r} mmkt err={got.err[:200]!r} mmkt out={got.out[:200]!r}"
    if got.out != exp_out:
        a, b = exp_out, got.out
        i = next((j for j in range(min(len(a), len(b))) if a[j] != b[j]), min(len(a), len(b)))
        return f"stdout differs at byte {i}: FastK {a[max(0, i - 60):i + 80]!r} vs mmkt {b[max(0, i - 60):i + 80]!r} (lens {len(a)}/{len(b)})"
    if ref.rc != 0 and unprog(ref.err) != unprog(got.err):
        if not (b"Cannot open" in ref.err and unprog(got.err).startswith(unprog(ref.err).rstrip(b"\n"))):
            return f"stderr differs: FastK {ref.err[:300]!r} vs mmkt {got.err[:300]!r}"
    return None


def known_difference(tool, args, pos, ref, got):
    """Labels differences already reported in notes/fuzz_report.md, so a
    long run is not flooded by them (FUZZ_STRICT=1 turns this off)."""
    if os.environ.get("FUZZ_STRICT"):
        return None
    if tool == "Tabex" and pos and got.rc == 0 and ref.rc == 0:
        # BUG-T1: a reversed address range: FastK prints the header (report
        # style) or nothing (-A); mmkt says "Nothing found"
        hdr_only = ref.out.count(b"\n") == 1 and ref.out.startswith(b"Opening")
        if (hdr_only or ref.out == b"") and (got.out == NOTHING or (got.out == b"" and NOTHING in got.err)):
            return "tabex-reversed-range"
    if tool == "Histex":
        for a in args:
            if a.startswith("-h") and ":" not in a:
                try:
                    v = int(a[2:])
                except ValueError:
                    continue
                if not 1 <= v <= 0x7FFF:
                    return "histex-h-single-value-unchecked"  # BUG-H1
    if tool == "Profex" and ref.rc != 0 and got.rc != 0 and ref.err == got.err and got.out == b"" and ref.out:
        return "profex-output-before-bad-argument"  # BUG-P1
    return None


def parts_entries(prefix, T):
    d, r = os.path.split(prefix)
    data = b""
    for p in range(1, T + 1):
        with open(os.path.join(d, f".{r}.ktab.{p}"), "rb") as f:
            data += f.read()[12:]
    return data


def read(p):
    with open(p, "rb") as f:
        return f.read()


def one_case(seed, i, work, fails, stats):
    rng = random.Random(f"count:{seed}:{i}")
    case = os.path.join(work, f"s{seed}_c{i}")
    shutil.rmtree(case, ignore_errors=True)
    for sub in ("tmp", "fkd", "mkd"):
        os.makedirs(os.path.join(case, sub))
    k = random_k(rng)
    T = rng.choice([1, 1, 1, 2, 3, 4, 5, 6, 7, 8])
    fmt = rng.choice(["fa", "fa", "fq"])
    gz = rng.random() < 0.3
    nfiles = rng.choice([1, 1, 1, 2, 3])
    if gz and T < nfiles <= 1.5 * T:  # FK-05: FastK hangs
        nfiles = T if T <= 3 else nfiles
    pool = []
    files = [gen_records(rng, k, SeqGen(rng, pool)) for _ in range(nfiles)]
    inputs = write_inputs(rng, case, files, fmt, gz)
    mode = rng.choices(["count", "prof", "rel"], weights=[45, 30, 25])[0]
    opts = ["-k%d" % k, "-T%d" % T]
    tcut = None
    if mode != "rel":
        r = rng.random()
        if r < 0.4:
            opts.append("-t")
            tcut = 1
        elif r < 0.8:
            tcut = rng.choice([1, 2, 3, 4, 10, 32767, 40000])
            opts.append("-t%d" % tcut)
    if mode == "prof":
        opts.append("-p")
    ref_prefix = None
    if mode == "rel":
        # a FastK table of other (overlapping) sequences to profile against
        rfiles = [gen_records(rng, k, SeqGen(rng, pool))]
        write_inputs(rng, case, rfiles, "fa", False, stem="ref_in")
        rT = rng.choice([1, 2, 4])
        rt = rng.choice([1, 1, 2, 3])
        ref_prefix = os.path.join(case, "ref")
        r = run([fk("FastK"), "-k%d" % k, "-T%d" % rT, "-t%d" % rt, "-P" + os.path.join(case, "tmp"), "-N" + ref_prefix, "ref_in0.fa"], case)
        if r.rc != 0:
            stats["fk_fail"] += 1
            shutil.rmtree(case, ignore_errors=True)
            return
        opts.append("-p:" + ref_prefix)
    names = [os.path.basename(p) for p in inputs]
    fk_cmd = [fk("FastK")] + opts + ["-P" + os.path.join(case, "tmp"), "-N" + os.path.join(case, "fkd", "x")] + names
    mk_cmd = [mk("FastK")] + opts + ["-N" + os.path.join(case, "mkd", "x")] + names
    if mode == "rel" and rng.random() < 0.3:
        mk_cmd = [c for c in mk_cmd if not c.startswith("-k")]  # M-5: k from the table
    with open(os.path.join(case, "cmd.txt"), "w") as f:
        f.write(f"cd {case}\n{shlex.join(fk_cmd)}\n{shlex.join(mk_cmd)}\n")
    t0 = time.time()
    rf = run(fk_cmd, case)
    if rf.rc != 0:
        stats["fk_fail"] += 1
        if os.environ.get("FUZZ_VERBOSE"):
            print(f"FastK failed: {shlex.join(fk_cmd)} {rf}", flush=True)
        shutil.rmtree(case, ignore_errors=True)
        return
    rm = run(mk_cmd, case)
    stats["cases"] += 1
    if rm.rc != 0:
        fails.record(case, "mmkt-count-failed", f"{shlex.join(mk_cmd)}\n{rm}")
        return
    fkx, mkx = os.path.join(case, "fkd", "x"), os.path.join(case, "mkd", "x")
    problems = []
    if mode != "rel":
        if read(fkx + ".hist") != read(mkx + ".hist"):
            problems.append(("hist-bytes", ".hist differs"))
        stats["hist"] += 1
    if tcut is not None:
        if read(fkx + ".ktab") != read(mkx + ".ktab"):
            problems.append(("ktab-stub", ".ktab stub differs"))
        if parts_entries(fkx, T) != parts_entries(mkx, T):
            problems.append(("ktab-entries", "table entries differ"))
        if T == 1 and read(os.path.join(case, "fkd", ".x.ktab.1")) != read(os.path.join(case, "mkd", ".x.ktab.1")):
            problems.append(("ktab-part", "part 1 bytes differ"))
        stats["ktab"] += 1

    listing_cache = {}

    def listing():
        """FastK's full Tabex -A listing of its table (correct: only
        address lookups hit the FastK bug), as a list and an index."""
        if not listing_cache:
            out = run([fk("Tabex"), "-A", fkx], case).out
            lines = [ln for ln in out.decode().split("\n") if "\t" in ln]  # not "Nothing found"
            listing_cache["lines"] = lines
            listing_cache["pos"] = {ln.split("\t")[0]: j for j, ln in enumerate(lines)}
        return listing_cache["lines"], listing_cache["pos"]

    def tabex_consistent(res, args):
        """Whether every k-mer Tabex printed is the table's entry there."""
        lines, posn = listing()
        txt = res.out.decode()
        if "-A" in "".join(args):
            got = [ln for ln in txt.split("\n") if ln]
            if not got:
                return True
            j = posn.get(got[0].split("\t")[0])
            if j is None:
                return False
            cut = next((int(a[2:]) for a in args if a.startswith("-t")), 0)
            for ln in got:
                while j < len(lines) and int(lines[j].split("\t")[1]) < cut:
                    j += 1
                if j >= len(lines) or lines[j] != ln:
                    return False
                j += 1
            return True
        for ln in txt.split("\n"):
            if ":" in ln and "=" in ln:
                idx, rest = ln.split(":", 1)
                kmer, c = rest.split("=")
                if lines[int(idx)] != f"{kmer.strip()}\t{int(c)}":
                    return False
        return True

    naive_cache = {}

    def naive_profiles():
        if not naive_cache:
            seqs = [s for f in files for s in f]
            if mode == "rel":
                lines, _ = listing_ref()
                tab = {}
                for ln in lines:
                    km, c = ln.split("\t")
                    x = 0
                    for ch in km:
                        x = 4 * x + "acgt".index(ch)
                    tab[x] = int(c)
            else:
                tab = naive_counts(seqs, k)
            naive_cache["A"] = naive_profiles_A(seqs, k, lambda x: tab.get(x, 0))
        return naive_cache["A"]

    def listing_ref():
        out = run([fk("Tabex"), "-A", ref_prefix], case).out
        return [ln for ln in out.decode().split("\n") if "\t" in ln], None

    def cross(tool, args, pos=()):
        """Each reader on each writer's files: readers must agree on the
        same files; writers must give the same text through one reader,
        else the naive model (profiles) or FastK's own full listing
        (Tabex addresses) decides whether FastK is the one that is wrong."""
        res = {}
        for who, exe in (("F", fk(tool)), ("M", mk(tool))):
            for tw, target in (("F", fkx), ("M", mkx)):
                res[who + tw] = run([exe] + args + [target] + list(pos), case)
        stats[tool] += 1
        line = shlex.join([tool] + args + ["x"] + list(pos))
        for ref, got, files_of in (("FF", "MF", "FastK"), ("FM", "MM", "mmkt")):
            d = same_text(res[ref], res[got], args, tool, True)
            if not d:
                continue
            kd = known_difference(tool, args, pos, res[ref], res[got])
            if kd:
                stats["known:" + kd] = stats.get("known:" + kd, 0) + 1
                continue
            if tool == "Tabex" and res[got].rc == 0 and tabex_consistent(res[got], args) and not tabex_consistent(res[ref], args):
                stats["fastk-bug:tabex-address-kmer"] = stats.get("fastk-bug:tabex-address-kmer", 0) + 1
                continue
            problems.append((f"{tool}-reader", f"FastK-{tool} vs mmkt-{tool} on {files_of}'s files: {line}: {d}"))
        # writers, through each reader
        if same_text(res["FF"], res["FM"], args, tool, False) is None or same_text(res["MF"], res["MM"], args, tool, False) is None:
            return
        d = same_text(res["MF"], res["MM"], args, tool, False)
        if tool == "Profex":
            naive = naive_profiles()
            mm = run([mk("Profex"), "-A", mkx], case).out
            ff = run([fk("Profex"), "-A", fkx], case).out
            if mm == naive:
                stats["fastk-bug:profiles"] = stats.get("fastk-bug:profiles", 0) + 1
                with open(os.path.join(fails.repro, "fastk_profile_bugs.log"), "a") as f:
                    f.write(f"{os.path.basename(case)}: FastK's profiles != naive ({ff == naive}); mmkt's == naive; {shlex.join(fk_cmd)}\n")
                return
            i = next((j for j in range(min(len(mm), len(naive))) if mm[j] != naive[j]), min(len(mm), len(naive)))
            d += f"; mmkt's profiles differ from the naive model at byte {i}: naive {naive[max(0, i - 40):i + 40]!r} mmkt {mm[max(0, i - 40):i + 40]!r}; FastK == naive: {ff == naive}"
        problems.append((f"{tool}-writer", f"{tool} text of FastK's vs mmkt's files: {line}: {d}"))

    if mode != "rel":
        for _ in range(3):
            cross("Histex", histex_args(rng))
    if tcut is not None:
        lines, _ = listing()
        kmers = [ln.split("\t")[0] for ln in lines[:: max(1, len(lines) // 50)]]
        n = len(lines)
        cross("Tabex", ["-A"])
        for _ in range(4):
            a, pos = tabex_args(rng, kmers, n, k)
            cross("Tabex", a, pos)
    if mode in ("prof", "rel"):
        nreads = sum(len(f) for f in files)
        cross("Profex", ["-A", "-z"])
        for _ in range(3):
            a, reads = profex_args(rng, nreads)
            # report style prints every position; skip it for huge inputs
            if not reads and "-z" not in "".join(a) and sum(len(s) for f in files for s in f) > 300_000:
                a = a + ["-z"]
            cross("Profex", a, reads)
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
    ap.add_argument("--start", type=int, default=0, help="first case index")
    ap.add_argument("--work", default=os.path.join(ROOT, "work", "count"), help="scratch (in LSF jobs: node-local /tmp)")
    ap.add_argument("--repro", default=os.path.join(ROOT, "repro", "auto"))
    a = ap.parse_args()
    os.makedirs(a.work, exist_ok=True)
    fails = Failures(a.repro, f"count_s{a.seed}")
    stats = {k: 0 for k in ("cases", "fk_fail", "hist", "ktab", "Histex", "Tabex", "Profex")}
    stats["secs"] = 0.0
    for i in range(a.start, a.start + a.iters):
        try:
            one_case(a.seed, i, a.work, fails, stats)
        except Exception as e:  # a harness problem: report and go on
            fails.record(os.path.join(a.work, f"s{a.seed}_c{i}"), "harness-error", repr(e), keep=False)
    print(f"count seed={a.seed} iters={a.iters}: {stats} failures={fails.n} {fails.kinds}", flush=True)
    sys.exit(1 if fails.n else 0)


if __name__ == "__main__":
    main()
