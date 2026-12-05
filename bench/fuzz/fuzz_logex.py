#!/usr/bin/env python3
"""Grammar-based differential fuzzing of mmkt's Logex against FastK's.

Every case builds 2-4 tables (sometimes up to 10) of one k from
overlapping random inputs (with FastK, or with mmkt), then runs both
Logex programs on the same random assignments (operators & | ^ -,
modulators * + - < > ., [] and {} filters, #, nesting), with random -T
and -h/-H ranges, and compares exit status, error text, every .hist,
.ktab stub and part byte for byte, and Tabex -A of the outputs. A share
of the expressions are mutated into (mostly) invalid ones to compare the
error messages.

    bench/fuzz/fuzz_logex.py --seed 1 --iters 200 [--work DIR] [--repro DIR]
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
from fuzzlib import ROOT, Failures, SeqGen, fk, gen_records, mk, random_k, run, unprog, write_inputs  # noqa: E402

MODS = "*+-<>."
STRICT = bool(os.environ.get("FUZZ_STRICT"))
NOTHING = b"\nNothing found in range given !\n"
SPACED_FILTERS = re.compile(r"[\]}]\s+[\[{]")
# FastK reads uninitialised memory for an empty filter list ([] or {}):
# its result is undefined (in practice [0] / {0}); mmkt keeps nothing
EMPTY_FILTER = re.compile(r"[\[{]\s*[\]}]")
CNT_VALS = [1, 1, 2, 2, 3, 4, 5, 7, 10, 20, 100, 32766, 32767, 40000]
GC_VALS = [0, 10, 25, 33, 40, 50, 60, 66, 75, 90, 100]


def ranges(rng, gc):
    vals = GC_VALS if gc else CNT_VALS
    items = []
    for _ in range(rng.choice([1, 1, 2, 3])):
        r = rng.random()
        a, b = sorted((rng.choice(vals), rng.choice(vals)))
        if r < 0.3:
            items.append(f"{a}")
        elif r < 0.5:
            items.append(f"{a}-")
        elif r < 0.7:
            items.append(f"-{b}")
        else:
            items.append(f"{a}-{b}" if rng.random() < 0.9 else f"{b}-{a}")
    sp = lambda: " " if rng.random() < 0.15 else ""  # noqa: E731
    return ("{" if gc else "[") + sp() + (sp() + "," + sp()).join(items) + sp() + ("}" if gc else "]")


class ExprGen:
    def __init__(self, rng, letters):
        self.rng = rng
        self.letters = letters
        self.used = set()

    def sp(self):
        return self.rng.choice(["", "", "", " ", "  "])

    def term(self, depth, modeless_ok):
        r = self.rng
        if depth <= 0 or r.random() < 0.35:
            c = r.choice(self.letters)
            self.used.add(c.upper())
            s = c if r.random() < 0.8 else c.lower()
        else:
            s = "(" + self.sp() + self.expr(depth - 1, modeless_ok) + self.sp() + ")"
        return s

    def factor(self, depth, modeless_ok):
        """# and filters around a terminal."""
        r = self.rng
        hashed = r.random() < 0.2
        if hashed:
            # inside #(...) without filters, modeless operators are allowed
            inner_ok = r.random() < 0.6
            s = "#" + self.sp() + self.term(depth, inner_ok)
        else:
            s = self.term(depth, modeless_ok)
        if r.random() < 0.25 and not (modeless_ok and not hashed):
            for f in range(r.choice([1, 1, 2])):
                # FastK allows no space between consecutive filters (BUG-L1)
                gap = self.sp() if f == 0 or STRICT else ""
                s += gap + ranges(r, r.random() < 0.3)
        return s

    def expr(self, depth, modeless_ok=False):
        r = self.rng
        n = r.choice([1, 2, 2, 3])
        s = self.factor(depth, modeless_ok)
        for _ in range(n - 1):
            op = r.choice("&&||^-")
            if op in "&|":
                m = "" if (modeless_ok and r.random() < 0.5) else r.choice(MODS)
                op = op + m
            s += self.sp() + op + (" " if op in "&|" else self.sp()) + self.factor(depth, modeless_ok)
        return s


def mutate(rng, s):
    s = list(s)
    for _ in range(rng.choice([1, 1, 2])):
        r = rng.random()
        pool = list("&|^-*+<>.#()[]{},0123456789ABCDKLZaz $!=")
        i = rng.randrange(len(s) + 1)
        if r < 0.4 and s:
            del s[min(i, len(s) - 1)]
        elif r < 0.8:
            s.insert(i, rng.choice(pool))
        elif s:
            s[min(i, len(s) - 1)] = rng.choice(pool)
    return "".join(s)


def hist_opt(rng):
    r = rng.random()
    vals = [1, 2, 3, 5, 9, 10, 40, 100, 32766, 32767, 40000]
    if r < 0.25:
        return []
    if r < 0.35:
        return [rng.choice(["-h", "-H"])]
    if r < 0.4:
        return [rng.choice(["-h0", "-H5:3", "-hx", "-h3:", "-h-2", "-h1:1", "-H40000"])]
    f = rng.choice(["-h", "-H"])
    if rng.random() < 0.3:
        return [f + str(rng.choice(vals))]
    a, b = sorted((rng.choice(vals), rng.choice(vals)))
    return [f"{f}{a}:{b}"]


def norm(err):
    return b"\n".join(ln.strip() for ln in unprog(err).split(b"\n") if ln.strip())


def read(p):
    try:
        with open(p, "rb") as f:
            return f.read()
    except FileNotFoundError:
        return None


def table_entries(prefix):
    """Entries in a FastK table (last value of the stub's index)."""
    try:
        with open(prefix + ".ktab", "rb") as f:
            d = f.read()
        return int.from_bytes(d[-8:], "little", signed=True)
    except OSError:
        return -1


def one_case(seed, i, work, fails, stats):
    rng = random.Random(f"logex:{seed}:{i}")
    case = os.path.join(work, f"s{seed}_c{i}")
    shutil.rmtree(case, ignore_errors=True)
    os.makedirs(os.path.join(case, "tmp"))
    k = random_k(rng)
    ntab = rng.choice([2, 2, 3, 3, 4]) if rng.random() < 0.9 else rng.randint(5, 10)
    pool = []
    builder = "fastk" if rng.random() < 0.8 else "mmkt"
    tabs = []
    for c in range(ntab):
        recs = gen_records(rng, k, SeqGen(rng, pool), max_total=rng.choice([2000, 20000, 60000]))
        write_inputs(rng, case, [recs], "fa", False, stem=f"in{c}_")
        T = rng.choice([1, 1, 2, 3, 4])
        t = rng.choice([1, 1, 1, 2, 3])
        name = os.path.join(case, "t" + "ABCDEFGHIJ"[c])
        exe = fk("FastK") if builder == "fastk" else mk("FastK")
        r = run([exe, f"-k{k}", f"-T{T}", f"-t{t}", "-P" + os.path.join(case, "tmp"), "-N" + name, f"in{c}_0.fa"], case)
        if r.rc != 0:
            stats["fk_fail"] += 1
            shutil.rmtree(case, ignore_errors=True)
            return
        tabs.append(name)
    letters = "ABCDEFGHIJ"[:ntab]
    t0 = time.time()
    problems = []
    for rep in range(rng.choice([2, 3, 4])):
        nass = rng.choice([1, 1, 2, 3])
        g = ExprGen(rng, letters)
        exprs = [g.expr(rng.choice([0, 1, 2, 3])) for _ in range(nass)]
        # refer to every table unless testing that error
        missing = [c for c in letters if c not in g.used]
        if missing and rng.random() < 0.9:
            exprs[-1] = "(" + exprs[-1] + ") |+ " + " |+ ".join(missing)
        bad = rng.random() < 0.3
        if bad:
            j = rng.randrange(nass)
            exprs[j] = mutate(rng, exprs[j])
        T = rng.choice([1, 1, 2, 3, 4, 5, 8])
        hopt = hist_opt(rng)
        ntabs_given = ntab
        if rng.random() < 0.03:
            ntabs_given = max(1, ntab - 1)  # tables not given / not referred
        res = {}
        for side, exe in (("fk", fk("Logex")), ("mk", mk("Logex"))):
            od = os.path.join(case, f"{side}{rep}")
            os.makedirs(od)
            ass = [os.path.join(od, f"o{j}") + "=" + e for j, e in enumerate(exprs)]
            cmd = [exe, f"-T{T}"] + hopt + ass + tabs[:ntabs_given]
            res[side] = (run(cmd, case, timeout=120), od, cmd)
        (rf, fod, fcmd), (rm, mod, mcmd) = res["fk"], res["mk"]
        with open(os.path.join(case, "cmd.txt"), "a") as f:
            f.write(f"cd {case}\n{shlex.join(fcmd)}\n{shlex.join(mcmd)}\n")
        stats["runs"] += 1
        stats["bad_exprs"] += bad
        wrapped_idx = set()
        if rf.crashed() and not rm.crashed():
            # FastK segfaults on a top-level #(...) with a filter inside
            # (Logex.c compile_expression returns its NULL table); the same
            # k-mers and counts come from (#(...))[1-], which FastK runs.
            wrapped = [("(" + e + ")[1-]") if e.lstrip().startswith("#") else e for e in exprs]
            wrapped_idx = {j for j, (w, e) in enumerate(zip(wrapped, exprs)) if w != e}
            if wrapped != exprs:
                od = os.path.join(case, f"fw{rep}")
                os.makedirs(od)
                ass = [os.path.join(od, f"o{j}") + "=" + e for j, e in enumerate(wrapped)]
                fcmd = [fk("Logex"), f"-T{T}"] + hopt + ass + tabs[:ntabs_given]
                rf, fod = run(fcmd, case, timeout=120), od
                stats["fk_wrapped"] = stats.get("fk_wrapped", 0) + 1
        fT = T
        # FastK's Logex with an empty input table at -T > 1 segfaults or,
        # now and then, silently writes wrong output (thread ranges): use
        # its -T1 output as the reference then
        empty_input = any(table_entries(t) == 0 for t in tabs[:ntabs_given])
        if T > 1 and not rm.crashed() and (rf.crashed() or (empty_input and rf.rc == 0)):
            # FastK's Logex also segfaults at higher -T when an input table
            # is empty (thread ranges); its -T1 output has the same content
            od = os.path.join(case, f"f1{rep}")
            os.makedirs(od)
            fcmd = [c if not c.startswith("-T") else "-T1" for c in fcmd]
            fcmd = [c.replace(fod + "/", od + "/") for c in fcmd]
            rf, fod, fT = run(fcmd, case, timeout=120), od, 1
            stats["fk_T1_fallback"] = stats.get("fk_T1_fallback", 0) + 1
            if empty_input:
                stats["fk_T1_empty_input"] = stats.get("fk_T1_empty_input", 0) + 1
        if rf.crashed() and not rm.crashed():
            stats["fk_crash"] += 1
            with open(os.path.join(fails.repro, "logex_fastk_crashes.log"), "a") as f:
                f.write(f"{shlex.join(fcmd)}\n  FastK {rf}\n  mmkt {rm}\n")
            continue
        if rm.crashed():
            problems.append(("logex-crash", f"{shlex.join(mcmd)}: {rm}"))
            continue
        if rf.rc == 0 and rm.rc == 0 and any(EMPTY_FILTER.search(e) for e in exprs):
            stats["fastk-ub:empty-filter"] = stats.get("fastk-ub:empty-filter", 0) + 1
            continue
        if rf.rc != 0 and not STRICT and any(SPACED_FILTERS.search(e) for e in exprs):
            stats["known:logex-space-between-filters"] = stats.get("known:logex-space-between-filters", 0) + 1
            continue
        if (rf.rc == 0) != (rm.rc == 0):
            problems.append(("logex-exit", f"{shlex.join(mcmd)}: FastK {rf} / mmkt {rm}"))
            continue
        if rf.rc != 0:
            stats["errors"] += 1
            if norm(rf.err) != norm(rm.err):
                problems.append(("logex-error-text", f"{shlex.join(mcmd)}:\n  FastK: {rf.err!r}\n  mmkt:  {rm.err!r}"))
            elif rf.err != rm.err:
                stats["known:logex-error-whitespace"] = stats.get("known:logex-error-whitespace", 0) + 1
                with open(os.path.join(fails.repro, "logex_error_whitespace.log"), "a") as f:
                    f.write(f"FastK {rf.err!r}\nmmkt  {rm.err!r}\n")
            continue
        stats["ok_runs"] += 1
        for j in range(nass):
            fo, mo = os.path.join(fod, f"o{j}"), os.path.join(mod, f"o{j}")
            for ext in (".hist", ".ktab"):
                a, b = read(fo + ext), read(mo + ext)
                if ext == ".ktab" and fT != T and a and b:
                    a, b = a[:4] + a[8:], b[:4] + b[8:]  # parts count differs
                if ext == ".ktab" and j in wrapped_idx and a and b:
                    a, b = a[:8] + a[12:], b[:8] + b[12:]  # (e)[1-] sets min count 1
                if ext == ".hist" and j in wrapped_idx:
                    continue  # (e)[1-] drops count-0 k-mers from the low bin
                if a != b:
                    problems.append((f"logex{ext}", f"{shlex.join(mcmd)}: o{j}{ext} differs (FastK {None if a is None else len(a)} B, mmkt {None if b is None else len(b)} B)"))
            if read(fo + ".ktab") is not None and fT != T:
                ents = lambda d, n: b"".join((read(os.path.join(d, f".o{j}.ktab.{p}")) or b"")[12:] for p in range(1, n + 1))  # noqa: E731
                if ents(fod, fT) != ents(mod, T):
                    problems.append(("logex-entries", f"{shlex.join(mcmd)}: o{j} entries differ from FastK -T1's"))
            elif read(fo + ".ktab") is not None:
                for p in range(1, T + 1):
                    a = read(os.path.join(fod, f".o{j}.ktab.{p}"))
                    b = read(os.path.join(mod, f".o{j}.ktab.{p}"))
                    if a != b:
                        problems.append(("logex-part", f"{shlex.join(mcmd)}: .o{j}.ktab.{p} differs"))
                        break
                if rng.random() < 0.3:
                    x = run([fk("Tabex"), "-A", mo], case)
                    y = run([mk("Tabex"), "-A", fo], case)
                    if x.out == NOTHING and y.out == b"" and NOTHING in y.err:
                        pass  # FK-16: mmkt's -A prints nothing for an empty table
                    elif x.rc != y.rc or x.out != y.out:
                        problems.append(("logex-tabex", f"Tabex -A of o{j}: FastK-on-mmkt {x} vs mmkt-on-FastK {y}"))
    stats["secs"] += time.time() - t0
    stats["cases"] += 1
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
    ap.add_argument("--work", default=os.path.join(ROOT, "work", "logex"))
    ap.add_argument("--repro", default=os.path.join(ROOT, "repro", "auto"))
    a = ap.parse_args()
    os.makedirs(a.work, exist_ok=True)
    fails = Failures(a.repro, f"logex_s{a.seed}")
    stats = {k: 0 for k in ("cases", "runs", "ok_runs", "errors", "bad_exprs", "fk_fail", "fk_crash")}
    stats["secs"] = 0.0
    for i in range(a.start, a.start + a.iters):
        try:
            one_case(a.seed, i, a.work, fails, stats)
        except Exception as e:
            fails.record(os.path.join(a.work, f"s{a.seed}_c{i}"), "harness-error", repr(e), keep=False)
    print(f"logex seed={a.seed} iters={a.iters}: {stats} failures={fails.n} {fails.kinds}", flush=True)
    sys.exit(1 if fails.n else 0)


if __name__ == "__main__":
    main()
