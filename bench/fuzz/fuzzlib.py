"""Shared pieces of the mmkt fuzzers: paths, process running, seeded input
generators, a naive k-mer model, and failure bookkeeping.

Nothing here writes outside the work and repro directories given to it.
"""

import gzip
import os
import random
import re
import shutil
import subprocess

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
FK = os.environ.get("FASTK_DIR", os.path.join(ROOT, "ref", "FASTK"))
# directory of FastK/Histex/Tabex/Profex/Logex/Fastmerge wrappers running `mmkt compat`
MK = os.environ.get("MMKT_SHIM_DIR", os.path.join(ROOT, "bench", "bin"))
MMKT = os.environ.get("MMKT_BIN", os.path.join(MK, "FastK"))

COMP = bytes.maketrans(b"acgtACGT", b"tgcaTGCA")
ENC = {ord("a"): 0, ord("c"): 1, ord("g"): 2, ord("t"): 3, ord("A"): 0, ord("C"): 1, ord("G"): 2, ord("T"): 3}


class Result:
    __slots__ = ("rc", "out", "err", "cmd")

    def __init__(self, rc, out, err, cmd):
        self.rc, self.out, self.err, self.cmd = rc, out, err, cmd

    def crashed(self):
        return self.rc == "TIMEOUT" or (isinstance(self.rc, int) and self.rc < 0)

    def __repr__(self):
        return f"rc={self.rc} out={len(self.out)}B err={self.err[:300]!r}"


def run(cmd, cwd, timeout=300, env=None, stdin=None):
    """Runs `cmd` (a list) in `cwd`; stdin is /dev/null unless bytes given."""
    try:
        p = subprocess.run(
            cmd,
            cwd=cwd,
            input=stdin,
            stdin=None if stdin is not None else subprocess.DEVNULL,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            timeout=timeout,
            env=env,
        )
        return Result(p.returncode, p.stdout, p.stderr, cmd)
    except subprocess.TimeoutExpired as e:
        return Result("TIMEOUT", e.stdout or b"", e.stderr or b"", cmd)


# Error messages start with the program's name: FastK's tools give their
# own, `mmkt compat` gives `mmkt`.
PROG = re.compile(rb"(?m)^(\s*)(?:mmkt|FastK|Histex|Tabex|Profex|Logex|Fastmerge):")


def unprog(err):
    """`err` with each line's leading program name replaced by `PROG:`."""
    return PROG.sub(rb"\1PROG:", err)


def fk(tool):
    return os.path.join(FK, tool)


def mk(tool):
    return os.path.join(MK, tool)


# ---------------------------------------------------------------- generator

IUPAC = b"RYKMSWBDHVNryk mswbdhvn"
JUNK = b"*-.0123456789xXuU"  # printable non-bases: both tools see an invalid base


def revcomp(s):
    return s.translate(COMP)[::-1]


def rand_acgt(rng, n, case):
    s = bytes(rng.choice(b"acgt") for _ in range(n))
    if case == "upper":
        return s.upper()
    if case == "mixed":
        return bytes(c ^ 0x20 if rng.random() < 0.3 else c for c in s)
    return s


class SeqGen:
    """Builds sequences from a mixture of segment kinds; keeps a pool of
    earlier segments so k-mers repeat (within and across sequences/files)."""

    def __init__(self, rng, pool=None, junk=True, iupac=True):
        self.rng = rng
        self.pool = pool if pool is not None else []
        self.junk = junk
        self.iupac = iupac
        self.case = rng.choice(["lower", "upper", "mixed", "lower"])

    def segment(self, room):
        r = self.rng
        kind = r.choices(
            ["rand", "nrun", "iupac", "homo", "tandem", "copy", "pal", "junk"],
            weights=[40, 6, 4 if self.iupac else 0, 5, 8, 20, 5, 2 if self.junk else 0],
        )[0]
        if kind == "rand":
            s = rand_acgt(r, min(room, r.choice([1, 5, 20, 60, 200, 1000, 5000])), self.case)
        elif kind == "nrun":
            s = (b"N" if r.random() < 0.7 else b"n") * min(room, r.choice([1, 2, 10, 100, 1000]))
        elif kind == "iupac":
            s = bytes(r.choice(IUPAC.replace(b" ", b"")) for _ in range(min(room, r.randint(1, 5))))
        elif kind == "homo":
            s = bytes([r.choice(b"acgtACGT")]) * min(room, r.choice([5, 20, 100, 1000]))
        elif kind == "tandem":
            u = rand_acgt(r, r.randint(1, 12), self.case)
            s = (u * (min(room, r.choice([30, 200, 2000])) // len(u) + 1))[:room]
        elif kind == "copy" and self.pool:
            s = r.choice(self.pool)
            if len(s) > room:
                a = r.randint(0, len(s) - room)
                s = s[a : a + room]
            if r.random() < 0.5:
                s = revcomp(s)
        elif kind == "pal":
            h = rand_acgt(r, min(max(room // 2, 1), r.randint(3, 40)), self.case)
            s = (h + revcomp(h))[:room]
        elif kind == "junk":
            s = bytes(r.choice(JUNK) for _ in range(min(room, r.randint(1, 3))))
        else:
            s = rand_acgt(r, min(room, 50), self.case)
        if kind in ("rand", "tandem", "pal") and len(s) >= 8 and r.random() < 0.3:
            self.pool.append(s)
            if len(self.pool) > 200:
                self.pool.pop(r.randrange(len(self.pool)))
        return s

    def seq(self, n):
        out = bytearray()
        while len(out) < n:
            out += self.segment(n - len(out))
        return bytes(out[:n])


def random_k(rng):
    """A k from 5 to 64: as often above 32 (128-bit codes) as below, and
    often at the edges between mmkt's code and word types (23/24, 32/33,
    38/39) and at the ends."""
    r = rng.random()
    if r < 0.25:
        return rng.choice([5, 23, 24, 31, 32, 33, 38, 39, 40, 63, 64])
    return rng.randint(5, 32) if r < 0.625 else rng.randint(33, 64)


def gen_records(rng, k, gen, scenario=None, max_total=400_000):
    """A list of sequences (bytes); includes a guard read with valid k-mers."""
    scenario = scenario or rng.choices(["reads", "long", "mixed", "clip", "tiny"], weights=[40, 25, 25, 4, 6])[0]
    recs = []
    if scenario == "reads":
        n = rng.choice([1, 3, 10, 100, 500, 2000])
        hi = rng.choice([40, 150, 300])
        for _ in range(n):
            recs.append(gen.seq(rng.randint(0, hi)))
    elif scenario == "long":
        for _ in range(rng.randint(1, 4)):
            recs.append(gen.seq(rng.choice([1000, 20000, 100000, 200000]) // rng.randint(1, 3)))
    elif scenario == "mixed":
        for _ in range(rng.randint(2, 200)):
            recs.append(gen.seq(rng.choice([0, 10, 50, 300, 3000, 30000])))
    elif scenario == "clip":
        # counts past the 32767 clip: homopolymer / short tandem runs
        b = rng.choice(b"acgtACGT")
        recs.append(bytes([b]) * rng.randint(32760 + k, 70000))
        u = rand_acgt(rng, rng.randint(1, 4), "lower")
        recs.append((u * 40000)[: rng.randint(30000, 80000)])
        for _ in range(rng.randint(0, 5)):
            recs.append(gen.seq(rng.randint(0, 3000)))
    else:  # tiny
        for _ in range(rng.randint(1, 5)):
            recs.append(gen.seq(rng.randint(0, k + 3)))
    # trim to the size budget
    total = 0
    out = []
    for s in recs:
        if total + len(s) > max_total:
            s = s[: max(0, max_total - total)]
        out.append(s)
        total += len(s)
    guard = rand_acgt(rng, max(k + rng.randint(0, 30), 40), "lower")
    out.insert(rng.randint(0, len(out)), guard)
    return out


def fasta_bytes(rng, recs, blank_lines=True):
    width = rng.choice([0, 0, 60, 80, 1, 7, 100])
    out = bytearray()
    for i, s in enumerate(recs):
        out += b">r%d" % i
        if rng.random() < 0.2:
            out += b" some description\twith tab"
        out += b"\n"
        if not s:
            out += b"\n"  # an empty sequence line (FastK reads that fine)
            continue
        if width == 0:
            lines = [s]
        else:
            lines = [s[j : j + width] for j in range(0, len(s), width)]
        for ln in lines:
            out += ln + b"\n"
            if blank_lines and rng.random() < 0.01:
                out += b"\n"
    if blank_lines and rng.random() < 0.1:
        out += b"\n\n"
    return bytes(out)


def fastq_bytes(rng, recs, empty_ok=True):
    out = bytearray()
    for i, s in enumerate(recs):
        if not s and not empty_ok:
            s = b"acgtacgt"
        q = bytes(rng.randint(33, 74) for _ in range(len(s)))
        out += b"@r%d\n%s\n+\n%s\n" % (i, s, q)
    return bytes(out)


def write_inputs(rng, d, files_recs, fmt, gz, stem="in"):
    """Writes each record list as one input file; returns the paths."""
    paths = []
    for j, recs in enumerate(files_recs):
        data = fasta_bytes(rng, recs) if fmt == "fa" else fastq_bytes(rng, recs)
        name = f"{stem}{j}.{fmt}" + (".gz" if gz else "")
        p = os.path.join(d, name)
        with open(p, "wb") as f:
            f.write(gzip.compress(data, compresslevel=1) if gz else data)
        paths.append(p)
    return paths


# ---------------------------------------------------------------- naive model


def canon_kmers(seq, k):
    """[(pos, canonical code)] for every all-acgt k-mer of seq."""
    out = []
    mask = (1 << (2 * k)) - 1
    fwd = rev = 0
    valid = 0
    sh = 2 * (k - 1)
    for i, b in enumerate(seq):
        c = ENC.get(b)
        if c is None:
            valid = 0
            continue
        fwd = ((fwd << 2) | c) & mask
        rev = (rev >> 2) | ((3 - c) << sh)
        valid += 1
        if valid >= k:
            out.append((i + 1 - k, min(fwd, rev)))
    return out


def decode(x, k):
    return "".join("acgt"[(x >> (2 * (k - 1 - i))) & 3] for i in range(k))


def naive_counts(seqs, k):
    d = {}
    for s in seqs:
        for _, x in canon_kmers(s, k):
            d[x] = d.get(x, 0) + 1
    return d


def naive_tabex_A(d, k, cut=1):
    return "".join(f"{decode(x, k)}\t{min(c, 32767)}\n" for x, c in sorted(d.items()) if min(c, 32767) >= cut).encode()


def naive_hist_A(d, low=1, high=32767):
    """Histex -A -h{low}:{high} of the counts (unique mode)."""
    h = {}
    for c in d.values():
        c = min(c, 32767)
        c = min(max(c, low), high)
        h[c] = h.get(c, 0) + 1
    return "".join(f"{f}\t{h[f]}\n" for f in range(low, high + 1) if h.get(f, 0) > 0).encode()


def naive_profiles_A(seqs, k, lookup):
    """Profex -A of every sequence, counts from lookup(code) -> int."""
    out = []
    for r, s in enumerate(seqs, 1):
        out.append(f"Read\t{r}\n")
        n = len(s) - k + 1
        if n <= 0:
            continue
        p = [0] * n
        for pos, x in canon_kmers(s, k):
            p[pos] = min(lookup(x), 32767)
        out.extend(f"{c}\n" for c in p)
    return "".join(out).encode()


# ---------------------------------------------------------------- bookkeeping


class Failures:
    def __init__(self, repro_dir, tag):
        self.repro = repro_dir
        self.tag = tag
        self.n = 0
        self.kinds = {}
        os.makedirs(repro_dir, exist_ok=True)

    def record(self, case_dir, kind, detail, keep=True):
        self.n += 1
        self.kinds[kind] = self.kinds.get(kind, 0) + 1
        dest = os.path.join(self.repro, f"{self.tag}_{os.path.basename(case_dir)}")
        if keep and self.kinds[kind] <= 3 and not os.path.exists(dest):
            # keep the first few of each kind (inputs and commands, not outputs)
            os.makedirs(dest, exist_ok=True)
            for f in os.listdir(case_dir):
                p = os.path.join(case_dir, f)
                if os.path.isfile(p) and (f.startswith(("in", "ref", ".ref", ".t")) or f.endswith(".txt") or f[:2] in ("tA", "tB", "tC", "tD", "tE", "tF", "tG", "tH", "tI", "tJ")):
                    if os.path.getsize(p) < 20_000_000:
                        shutil.copy(p, dest)
        with open(os.path.join(self.repro, f"{self.tag}_failures.log"), "a") as f:
            f.write(f"== {os.path.basename(case_dir)} {kind}\n{detail}\n")
        print(f"FAIL {os.path.basename(case_dir)} {kind}: {detail[:400]}", flush=True)
