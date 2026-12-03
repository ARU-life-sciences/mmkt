#!/usr/bin/env python3
"""Builds the TSV tables of perf_scope.typ from runs.txt (the profiling
jobs' logs: RUN lines with wall/user/sys/peak RSS, then mmkt's MMKT_TIMING
phase times, summed over rounds; TIME lines from the validation job)."""
import re
import sys
from pathlib import Path

here = Path(__file__).resolve().parent
RUN = re.compile(r"^RUN (.+?)\s+wall\s+([0-9.]+) user\s+([0-9.]+) sys\s+([0-9.]+) rss\s+(\d+) MB rc (\d+)")
PHASE = re.compile(r"^\s+(\S+)\s+([0-9.]+)s(?:\s+\((\d+) times\))?$")
TIME = re.compile(r"^TIME (\w+): ([0-9.]+)s, (\d+) MB peak")
VERB = re.compile(r"^mmkt: read ([0-9.]+)s, count ([0-9.]+)s, write ([0-9.]+)s")
TWALL = re.compile(r"^TIME wall ([0-9.]+) s user ([0-9.]+) sys ([0-9.]+) rss (\d+) KB")


def parse(path):
    runs, src, sec, cur = {}, "", "", None
    for line in open(path):
        line = line.rstrip("\n")
        if line.startswith("#### "):
            src, sec = line[5:].split()[0], ""
        elif line.startswith("## "):
            sec = line[3:].strip()
        elif m := RUN.match(line):
            cur = dict(wall=float(m[2]), user=float(m[3]), sys=float(m[4]), rss=int(m[5]) / 1024, rc=int(m[6]), ph={}, n={})
            runs[(src, sec, m[1].strip())] = cur
        elif m := TIME.match(line):
            cur = dict(wall=float(m[2]), rss=int(m[3]) / 1024, ph={}, n={})
            runs[(src, sec, m[1])] = cur
        elif sec.startswith("mmkt count") and (m := TWALL.match(line)):
            cur = runs.setdefault((src, sec, "run"), dict(ph={}, n={}))
            cur.update(wall=float(m[1]), user=float(m[2]), sys=float(m[3]), rss=int(m[4]) / 1024 / 1024)
        elif sec.startswith("mmkt count") and (m := VERB.match(line)):
            cur = runs.setdefault((src, sec, "run"), dict(ph={}, n={}))
            cur["ph"]["read"] = float(m[1])
        elif cur is not None and (m := PHASE.match(line)):
            cur["ph"][m[1]] = cur["ph"].get(m[1], 0.0) + float(m[2])
            cur["n"][m[1]] = cur["n"].get(m[1], 0) + int(m[3] or 1)
    return runs


runs = parse(here / "runs.txt")
T1, TN, RD, VAL = "mmkt_prof_t1.406683", "mmkt_prof_tn.406703", "mmkt_prof_rounds.407245", "mmkt_real.404230"


def get(src, sec, label):
    return runs[(src, sec, label)]


def f(x, d=1):
    return f"{x:.{d}f}"


def write(name, header, rows):
    with open(here / name, "w") as o:
        print("\t".join(header), file=o)
        for r in rows:
            print("\t".join(str(x) for x in r), file=o)


# 1. Head to head: FastK vs mmkt (wall seconds, peak GB)
head = []


def pair(work, T, fk, mk):
    head.append((work, T, f(fk["wall"]), f(mk["wall"]), f(fk["wall"] / mk["wall"], 2) + "x", f(fk["rss"], 1), f(mk["rss"], 1)))


for k in (23, 31):
    pair(f"assembly, count k{k}", 1, get(T1, f"count, k{k}, T1", f"fk genome k{k}"), get(T1, f"count, k{k}, T1", f"mk genome k{k}"))
    for T in (4, 16):
        s = f"genome k{k} T{T}"
        pair(f"assembly, count k{k}", T, get(TN, s, f"fk count T{T}"), get(TN, s, f"mk count T{T} (tmp, T parts)"))
pair("HiFi 3 Gb sample, count k31", 1, get(RD, "", "fk k31 T1"), get(RD, "", "mk k31 T1 -M4"))
pair("HiFi all 26.8 Gb, count k31", 7, get(VAL, "", "fk_reads"), get(VAL, "", "mk_reads"))
for k in (23, 31):
    pair(f"chr1 self -p k{k}", 1, get(T1, f"profiles, k{k}, T1", f"fk chr1 self -p k{k}"), get(T1, f"profiles, k{k}, T1", f"mk chr1 self -p k{k}"))
pair("chr1 self -p k31", 16, get(TN, "genome k31 T16", "fk self -p chr1 T16"), get(TN, "genome k31 T16", "mk self -p chr1 T16"))
for T in (4, 16):
    s = f"genome k31 T{T}"
    pair("chr1 -p:assembly table k31", T, get(TN, s, f"fk -p:table chr1 T{T}"), get(TN, s, f"mk -p:table chr1 T{T}"))
pair("Logex chr1 &. chr2, k31", 1, get(T1, "tables, k31, T1", "fk Logex A&.B k31"), get(T1, "tables, k31, T1", "mk Logex A&.B k31"))
for T in (4, 8, 16):
    s = f"genome k31 T{T}"
    pair("Logex assembly &. chr1, k31", T, get(TN, s, f"fk Logex genome&chr1 T{T}"), get(TN, s, f"mk Logex genome&chr1 T{T}"))
pair("Fastmerge 4 tables, k31", 1, get(T1, "tables, k31, T1", "fk Fastmerge 4 k31"), get(T1, "tables, k31, T1", "mk Fastmerge 4 k31"))
write("head.tsv", ("work", "threads", "FastK s", "mmkt s", "speed-up", "FastK GB", "mmkt GB"), head)

# 2. Where mmkt's time goes (seconds; scatter and sort summed over rounds)
PH = ("pass1", "scatter", "sort", "hist")
WR = ("w:index", "w:parts", "w:stub")


def phase_row(work, T, r, read=None):
    p = r["ph"]
    rounds = r["n"].get("sort", 1)
    write_s = sum(p.get(x, 0) for x in WR)
    known = sum(p.get(x, 0) for x in PH) + write_s + (read or 0)
    return (work, T, rounds, f(r["wall"]), *(f(p.get(x, 0), 2) for x in PH), f(write_s, 2), f(r["wall"] - known, 2), f(r["sys"]))


ph = []
for k in (23, 31):
    ph.append(phase_row(f"assembly k{k}", 1, get(T1, f"count, k{k}, T1", f"mk genome k{k}")))
for k in (23, 31):
    for T in (4, 8, 16):
        ph.append(phase_row(f"assembly k{k}", T, get(TN, f"genome k{k} T{T}", f"mk count T{T} (tmp, T parts)")))
for g in (4, 12, 32):
    ph.append(phase_row(f"HiFi 3 Gb k31, --mem {g}", 1, get(RD, "", f"mk k31 T1 -M{g}")))
ph.append(phase_row("HiFi 3 Gb k23, --mem 4", 1, get(RD, "", "mk k23 T1 -M4")))
FULL = "mmkt_prof_full.408551"
for g in (4, 32):
    key = (FULL, f"mmkt count k31 T8 --mem {g}", "run")
    if key in runs and "wall" in runs[key]:
        r = runs[key]
        row = list(phase_row(f"HiFi 26.8 Gb k31, --mem {g}", 8, r, r["ph"].get("read")))
        ph.append(tuple(row))
write("phases.tsv", ("work", "threads", "rounds", "wall", *PH, "write", "other", "sys"), ph)

# 3. Writing the table: Lustre vs node-local, T part files vs one
wr = []
for k in (23, 31):
    for T in (4, 8, 16):
        s = f"genome k{k} T{T}"
        a, b, c, d = (get(TN, s, f"mk count T{T} ({x})") for x in ("tmp, T parts", "lustre, T parts", "lustre, 1 part", "no table"))
        wr.append((k, T, f(d["wall"]), f(a["wall"]), f(b["wall"]), f(c["wall"]), f(b["ph"]["w:parts"], 2), f(c["ph"]["w:parts"], 2)))
write("write.tsv", ("k", "threads", "no table", "/tmp, T parts", "Lustre, T parts", "Lustre, 1 part", "w:parts T", "w:parts 1"), wr)
# 4. Real data at 7 threads (validation job; tables and outputs on Lustre)
REAL = [
    ("reads", "count the HiFi reads, all counts (-t1)"),
    ("asm_rel", "profile the assembly against the reads table"),
    ("sample_rel", "profile 2,000 reads against the reads table"),
    ("asm_self", "count the assembly with its own profiles (-p)"),
    ("logex", "Logex, 4 expressions with tables, reads & assembly"),
    ("logex_h", "Logex -h2:100, 1 expression with a table"),
    ("merge", "Fastmerge -ht: reads, assembly, chr1, chr2"),
]
real = []
for key, what in REAL:
    a, b = get(VAL, "", "fk_" + key), get(VAL, "", "mk_" + key)
    real.append((what, f(a["wall"]), f(b["wall"]), f(a["wall"] / b["wall"], 2) + "x", f(a["rss"], 1), f(b["rss"], 1)))
write("real.tsv", ("work", "FastK s", "mmkt s", "speed-up", "FastK GB", "mmkt GB"), real)
print(f"{len(runs)} runs parsed; wrote head.tsv ({len(head)}), phases.tsv ({len(ph)}), write.tsv ({len(wr)}), real.tsv ({len(real)})", file=sys.stderr)
