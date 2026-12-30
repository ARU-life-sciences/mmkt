#!/usr/bin/env python3
"""Synthetic inputs for golden MerquryFK runs (seeded, deterministic).

Writes into the current directory:
  reads.fa              diploid reads, 15x per haplotype, 0.3% substitutions,
                        an organelle at ~1500x, a reads-only contaminant
  asm1.fa / asm1.fa.gz  haplotype 1 with errors, an N gap, soft-masking, an IUPAC base,
                        a short record, a k-long record, an all-N record, an
                        assembly-only contig and a false duplication
  asm2.fa               haplotype 2 with a few errors
  edge.fa               asm1 plus an empty record and an all-lowercase-n record
"""
import gzip
import random

R = random.Random(20261230)


def rnd(n):
    return "".join(R.choices("ACGT", k=n))


def mutate(s, rate):
    s = list(s)
    for i in range(len(s)):
        if R.random() < rate:
            s[i] = R.choice([b for b in "ACGT" if b != s[i]])
    return "".join(s)


def revcomp(s):
    return s[::-1].translate(str.maketrans("ACGTacgtN", "TGCAtgcaN"))


E5, E2, E3 = rnd(5000), rnd(2000), rnd(800)
hap1 = {
    "chrA": rnd(100_000) + E5 + rnd(50_000) + E2 + rnd(60_000) + E5 + rnd(40_000) + E3 + rnd(30_000),
    "chrB": rnd(80_000) + E5 + rnd(70_000) + E3 + rnd(20_000) + E5 + E5 + rnd(30_000) + E2,
    "chrC": rnd(120_000) + E3 + rnd(30_000),
}
chrM = rnd(16_000)
hap2 = {}
for name, s in hap1.items():
    t = mutate(s, 1 / 300)
    if name == "chrA":
        t = t[:200_000] + t[203_000:]  # 3 kb deletion
    if name == "chrC":
        t = t[:50_000] + rnd(2000) + t[50_000:]  # 2 kb insertion
    hap2[name] = t
contam_reads = rnd(20_000)  # in the reads only


def reads(seq, depth, out, err=0.003):
    n = int(len(seq) * depth / 10_000) + 1
    for _ in range(n):
        ln = R.randint(8000, 12000)
        if ln >= len(seq):
            ln = len(seq)
        a = R.randint(0, len(seq) - ln)
        r = mutate(seq[a:a + ln], err)
        if R.random() < 0.5:
            r = revcomp(r)
        out.append(r)


rs = []
for h in (hap1, hap2):
    for s in h.values():
        reads(s, 15, rs)
reads(chrM, 1500, rs)
reads(contam_reads, 10, rs)
R.shuffle(rs)
with open("reads.fa", "w") as f:
    for i, r in enumerate(rs):
        f.write(f">r{i}\n{r}\n")


def put_errors(s, n):
    s = list(s)
    for _ in range(n):
        i = R.randrange(len(s))
        s[i] = R.choice([b for b in "ACGT" if b != s[i]])
    return "".join(s)


def wrap(s, w=80):
    return "\n".join(s[i:i + w] for i in range(0, len(s), w))


a = dict(hap1)
a["chrA"] = put_errors(a["chrA"], 20)
a["chrA"] = a["chrA"][:150_000] + "N" * 100 + a["chrA"][150_100:]
b = a["chrB"]
b = b[:40_000] + b[40_000:41_000].lower() + b[41_000:]
b = ("T" if b[0] != "T" else "G") + b[1:]  # an error at the first base
a["chrB"] = put_errors(b, 10)
c = a["chrC"]
c = c[:70_000] + "R" + c[70_001:]
c = c[:-1] + ("A" if c[-1] != "A" else "C")  # an error at the last base
a["chrC"] = c
asm1 = [
    ("chrA", a["chrA"]),
    ("short", hap1["chrA"][5000:5020]),
    ("chrB", a["chrB"]),
    ("allN", "N" * 100),
    ("exactk", hap1["chrA"][7000:7031]),
    ("chrC", a["chrC"]),
    ("asmcontam", rnd(3000)),
    ("dup", hap1["chrB"][10_000:20_000]),
    ("chrM", chrM),
]
asm2 = [(n, put_errors(s, 8)) for n, s in hap2.items()] + [("chrM", chrM)]


def write(path, recs):
    text = "".join(f">{n} some description\n{wrap(s)}\n" if s else f">{n}\n" for n, s in recs)
    if path.endswith(".gz"):
        with gzip.open(path, "wt") as f:
            f.write(text)
    else:
        with open(path, "w") as f:
            f.write(text)


write("asm1.fa", asm1)
write("asm1.fa.gz", asm1)
write("asm2.fa", asm2)
write("edge.fa", asm1[:2] + [("empty", "")] + asm1[2:4] + [("lowern", "n" * 50)] + asm1[4:])
