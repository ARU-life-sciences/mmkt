#!/usr/bin/env python3
"""Tables for perf_results.typ from the job logs gathered in runs.txt.

Every ratio is taken within one job (one node). Timings are the faster of
the repeats (one repeat of one job stalled on its node; see runs.txt).
Run from reports/: python3 perf_results/collect.py
"""
import re
import statistics
from collections import defaultdict
from pathlib import Path

here = Path(__file__).parent
jobs = {}
name = None
for line in (here / "runs.txt").read_text().splitlines():
    if line.startswith("#### "):
        name = line[5:].strip()
        jobs[name] = []
    elif name:
        jobs[name].append(line)


def write(file, header, rows):
    with open(here / file, "w") as f:
        f.write("\t".join(header) + "\n")
        for r in rows:
            f.write("\t".join(str(x) for x in r) + "\n")


def runs(job):
    """label -> list of (wall s, rss MB) from variants.sh / count_reads.sh RUN lines."""
    out = defaultdict(list)
    for l in jobs[job]:
        m = re.match(r"RUN (\S+)\s+(?:rep \d+ )?wall\s+([\d.]+) .*rss\s+(\d+) MB rc 0", l)
        if m:
            out[m[1]].append((float(m[2]), int(m[3])))
    return out


def best(v):
    return min(w for w, _ in v), max(r for _, r in v) / 1024


def x(a, b):
    return f"{a / b:.2f}x"


# assembly: committed build vs now, and now vs FastK, each within one job
rows = []
for T in (1, 8):
    for k in (23, 31):
        base = runs(next(j for j in jobs if j.startswith(f"mmkt_asm_T{T}_k{k}.")))
        fk = runs(next(j for j in jobs if j.startswith(f"mmkt_asmfk_T{T}_k{k}.")))
        (b, _), (n1, _) = best(base["base"]), best(base["new"])
        (f, fgb), (n2, ngb) = best(fk["fastk"]), best(fk["new"])
        rows.append((k, T, f"{b:.1f}", f"{n1:.1f}", x(b, n1), f"{f:.1f}", f"{n2:.1f}", x(f, n2), f"{fgb:.1f}", f"{ngb:.1f}"))
write("asm.tsv", ("k", "threads", "2067aeb s", "now s", "gain", "FastK s", "now s", "speed-up", "FastK GB", "now GB"), rows)

# the full HiFi read set, 8 threads, one job
r = runs(next(j for j in jobs if j.startswith("mmkt_cr6.")))
what = {
    "stream4": "mmkt, --mem 4, input streamed (now)",
    "hold4": "mmkt, --mem 4, input held (MMKT_STREAM=0)",
    "stream12": "mmkt, --mem 12, input streamed",
    "fastk": "FastK -t1 (-M12)",
}
f = best(r["fastk"])[0]
write("reads.tsv", ("run", "wall s", "peak GB", "vs FastK"),
      [(what[l], f"{best(r[l])[0]:.0f}", f"{best(r[l])[1]:.1f}", x(f, best(r[l])[0])) for l in what])

# sort memory 4 vs 12 GB on the assembly (k31), and opening its table
mem, opn = [], []
for T in (1, 8):
    j = jobs[next(j for j in jobs if j.startswith(f"mmkt_om_T{T}."))]
    m = defaultdict(list)
    p = defaultdict(list)
    for l in j:
        if a := re.match(r"MEM (\d+) rep \d+ wall ([\d.]+) rss (\d+) MB", l):
            m[a[1]].append((float(a[2]), int(a[3])))
        if a := re.match(r"PROF (\w+) rep \d+ wall ([\d.]+) rss (\d+) MB", l):
            p[a[1]].append((float(a[2]), int(a[3])))
    for g in ("4", "12"):
        mem.append((T, g, f"{best(m[g])[0]:.1f}", f"{best(m[g])[1]:.1f}"))
    o, n = best(p["old"]), best(p["new"])
    opn.append((T, f"{o[0]:.2f}", f"{n[0]:.2f}", f"{o[1] * 1024:.0f}", f"{n[1] * 1024:.0f}"))
write("mem.tsv", ("threads", "--mem GB", "wall s", "peak GB"), mem)
write("open.tsv", ("threads", "before s", "now s", "before MB", "now MB"), opn)

# -p:TABLE against the reads table (the probing change), 3 threads
t = defaultdict(list)
for l in jobs[next(j for j in jobs if j.startswith("ptab_final."))]:
    if a := re.match(r"TIME (\w+)_(\w+)_(cold|warm) wall ([\d.]+)", l):
        t[(a[2], a[3], a[1])].append(float(a[4]))
names = {
    "one": "1 read",
    "mb1": "1 Mb of reads",
    "s2k": "2,000 reads",
    "chr1": "chr1 (47 Mb)",
    "asm": "the assembly (604 Mb)",
}
rows = []
for q, label in names.items():
    for c in ("warm", "cold"):
        b, n, f = (min(t[(q, c, w)]) for w in ("base", "new", "fk"))
        rows.append((label, c, f"{b:.1f}", f"{n:.1f}", f"{f:.1f}", x(f, n)))
write("ptab.tsv", ("query", "page cache", "2067aeb s", "now s", "FastK s", "speed-up"), rows)

# single changes, each measured before/after within one job
def phases(job, label):
    """per rep: (wall, {phase: s}) of variants.sh RUN lines with a label."""
    out = []
    for l in jobs[job]:
        m = re.match(rf"RUN {label}\s+rep \d+ wall\s+([\d.]+) .*\| (.*)", l)
        if m:
            out.append((float(m[1]), dict((k, float(v)) for k, v in re.findall(r"(\S+)=([\d.]+)s?", m[2]))))
    return out


def rng(v, fmt="{:.1f}"):
    lo, hi = min(v), max(v)
    return fmt.format(lo) if fmt.format(lo) == fmt.format(hi) else f"{fmt.format(lo)}--{fmt.format(hi)}"


rows = []
lf = next(j for j in jobs if j.startswith("mmkt_leaf."))
o, n = phases(lf, "old"), phases(lf, "new")
rows.append(("sort: one insertion sort only if no slot holds > 16 keys", "assembly k31, T1: sort s", rng([p["sort"] for _, p in o]), rng([p["sort"] for _, p in n])))
rows.append(("", "the same, wall s", rng([w for w, _ in o]), rng([w for w, _ in n])))
sp = {}
for name in ("mmkt_sprof.", "mmkt_sprof_nt0."):
    j = jobs[next(j for j in jobs if j.startswith(name))]
    sc = next(float(re.search(r"([\d.]+)s", l)[1]) for l in j if l.strip().startswith("scatter"))
    cm = next(int(l.split()[0].replace(",", "")) for l in j if "cache-misses" in l)
    sp[name] = (sc, cm)
rows.append(("scatter: non-temporal stores of whole cache lines", "assembly k31, T1: scatter s", f"{sp['mmkt_sprof_nt0.'][0]:.1f}", f"{sp['mmkt_sprof.'][0]:.1f}"))
rows.append(("", "the same, cache misses (M)", f"{sp['mmkt_sprof_nt0.'][1] / 1e6:.0f}", f"{sp['mmkt_sprof.'][1] / 1e6:.0f}"))
lw = defaultdict(list)
for l in jobs[next(j for j in jobs if j.startswith("mmkt_lw2."))]:
    if m := re.match(r"RUN (\S+) (\S+) rep \d+ wall [\d.]+ \| .*w:parts=([\d.]+)s", l):
        lw[m[1]].append(float(m[3]))
rows.append(("table write: one contiguous run of >= 8 MB per thread", "assembly k31, T8, Lustre, 1 part: write s", rng(lw["old"], "{:.2f}"), rng(lw["new"], "{:.2f}")))
rows.append(("", "the same, 8 parts", rng(lw["old_parts"], "{:.2f}"), rng(lw["new_parts"], "{:.2f}")))
for T in (8, 4):
    rd = defaultdict(list)
    for l in jobs[next(j for j in jobs if j.startswith(f"readfinal_t{T}."))]:
        if m := re.match(r"RUN (base|final) (\S+)\s+wall.* read ([\d.]+) s", l):
            rd[(m[1], m[2])].append(float(m[3]))
    rows.append(("reading: chunks parsed on all threads (as mmft)" if T == 8 else "", f"HiFi reads (26.8 Gb, gzip), T{T}: read s", rng(rd[("base", "reads")]), rng(rd[("final", "reads")])))
    if T == 8:
        rows.append(("", "assembly (gzip), T8: read s", rng(rd[("base", "asm.fa.gz")], "{:.2f}"), rng(rd[("final", "asm.fa.gz")], "{:.2f}")))
write("kernels.tsv", ("change", "measure", "before", "after"), rows)

# Logex on the real tables (reads 888 M entries, assembly 370 M, chr1), the
# Logex agent's final jobs: cached on node-local disk, and from Lustre
cases = {
    "four": "4 expressions with tables, reads & assembly",
    "cn": "-h2:100 A&+B[2-], a histogram only",
    "chr1": "assembly &. chr1",
}
rows = []
for job, where in (("lx_final2.", "cached"), ("lx_final2_lustre.", "Lustre")):
    t = defaultdict(list)
    for l in jobs[next(j for j in jobs if j.startswith(job))]:
        if m := re.match(r"RUN (?:lustre )?(\w+) T(\d+) (\w+)\s+wall\s+([\d.]+) .*rss\s+(\d+) MB rc 0", l):
            t[(m[1], int(m[2]), m[3])].append((float(m[4]), int(m[5])))
    for c, label in cases.items():
        for T in sorted({k[1] for k in t if k[0] == c}):
            f, b, n = (best(t[(c, T, v)]) for v in ("fk", "base", "v10"))
            rows.append((label, where, T, f"{f[0]:.1f}", f"{b[0]:.1f}", f"{n[0]:.1f}", x(f[0], n[0]), f"{f[1] * 1024:.0f}", f"{n[1] * 1024:.0f}"))
write("logex.tsv", ("work", "tables", "threads", "FastK s", "2067aeb s", "now s", "speed-up", "FastK MB", "now MB"), rows)

# hash-table memory on the full read set, 8 threads: each job on one node
def peaks(job):
    """label -> [(wall, peak GiB, phase where reached)] from count_reads.sh with MMKT_RSS."""
    out, label = defaultdict(list), None
    for l in jobs[job]:
        if m := re.match(r"RUN (\S+)\s+wall\s+([\d.]+)", l):
            label, wall = m[1], float(m[2])
        elif m := re.match(r"\s+peak ([\d.]+) GiB, reached by the end of (\S+)", l):
            out[label.removesuffix("_b")].append((wall, float(m[1]), m[2]))
    return out


rows = []
steps = [
    ("mmkt_cr9.", "wide", "12-byte slots, at most 3/4 full (before)"),
    ("mmkt_cr9.", "pack", "8-byte slots, at most 7/8 full"),
    ("mmkt_cr9.", "packm2", "the same with --mem 2"),
    ("mmkt_cr9.", "packm1", "the same with --mem 1"),
    ("mmkt_cr11.", "fullfill", "8-byte slots, 7/8, 4 GB fills throughout"),
    ("mmkt_cr11.", "final", "the same, 1 GB fills once hashing (now)"),
]
for job, label, what in steps:
    j = next(x for x in jobs if x.startswith(job))
    node = next(l for l in jobs[j] if l.startswith("host")).split()[1]
    v = peaks(j)[label]
    rows.append((node, what, rng([w for w, _, _ in v], "{:.0f}"), rng([p for _, p, _ in v]), v[0][2]))
write("memory.tsv", ("node", "hash tables", "wall s", "peak GiB", "peak during"), rows)

# the real-data validation (bench/validate/real_reads.sh, 7 threads): the
# run on 2067aeb and the run on the final build, each one job on one node
def timed(job):
    """step -> (wall s, peak GB) from the TIME lines."""
    out = {}
    for l in jobs[job]:
        if m := re.match(r"TIME (\S+): ([\d.]+)s, (\d+) MB peak, rc=0", l):
            out[m[1]] = (float(m[2]), int(m[3]) / 1024)
    return out


old, new = timed("mmkt_real.404230"), timed("mmkt_real2.543840")
steps = [
    ("reads", "count the reads, FastK's options (-M12)"),
    ("reads/mn", "count the reads, mmkt count (--mem 4)"),
    ("asm_rel", "profile the assembly against the reads table"),
    ("sample_rel", "profile 2,000 reads against the reads table"),
    ("asm_self", "count and self-profile the assembly (-p)"),
    ("logex", "Logex, 4 expressions with tables"),
    ("logex_h", "Logex, a histogram only (-h2:100)"),
    ("merge", "Fastmerge of four tables"),
    ("merqury", "MerquryFK on each tool's reads table"),
]
rows = []
for step, label in steps:
    a, f = (step.split("/")[0], "mn") if "/" in step else (step, "mk")
    of, om, nf, nm = old[f"fk_{a}"], old[f"{f}_{a}"], new[f"fk_{a}"], new[f"{f}_{a}"]
    rows.append((label, f"{of[0]:.0f}", f"{om[0]:.0f}", x(of[0], om[0]), f"{nf[0]:.0f}", f"{nm[0]:.0f}", x(nf[0], nm[0]), f"{nf[1]:.1f}", f"{nm[1]:.1f}"))
write("real.tsv", ("step", "FastK s", "2067aeb s", "speed-up", "FastK s", "now s", "speed-up", "FastK GB", "now GB"), rows)
