"""Compares mmkt shared/windows outputs with the FastK route (see windows_shared.sh)."""
import csv
import math
import sys

d = sys.argv[1]
k = int(sys.argv[2]) if len(sys.argv) > 2 else 21
ok = True

# shared
tot = {l.split("\t")[0]: l.split("\t")[1] or "0" for l in open(f"{d}/totals.tsv").read().split("\n") if l}
lx = {}
for l in open(f"{d}/logex.tsv"):
    f, s = l.rstrip("\n").split("\t")
    s = s or "0"  # Histex -A prints nothing for an empty histogram
    a, b = f.split("/p")[1].split(".hist")[0].split("_")
    lx[(f"c{int(a) + 1}", f"c{int(b) + 1}")] = int(s)
rows = list(csv.DictReader(open(f"{d}/shared.tsv"), delimiter="\t"))
bad = 0
for r in rows:
    a, b = r["a"], r["b"]
    want = (int(tot[a]), int(tot[b]), lx[(a, b)])
    got = (int(r["kmers_a"]), int(r["kmers_b"]), int(r["shared"]))
    if want != got:
        bad += 1
        print(f"shared {a} {b}: FastK {want} mmkt {got}")
    j = got[2] / (got[0] + got[1] - got[2])
    if abs(float(r["jaccard"]) - j) > 1e-6:
        bad += 1
print(f"shared: {len(rows)} pairs, {len(lx)} from Logex, {bad} differ; e.g. {rows[0]['a']}-{rows[0]['b']}: "
      f"{rows[0]['shared']} shared of {rows[0]['kmers_a']}/{rows[0]['kmers_b']}, J {rows[0]['jaccard']}")
ok &= bad == 0 and len(rows) == len(lx) == 28

# windows
npos = None
for l in open(f"{d}/fa/c1.fa"):
    pass
L = sum(len(l.strip()) for l in open(f"{d}/fa/c1.fa") if not l.startswith(">"))
npos = L - k + 1


def make_windows(minlen, window, step):  # ploidyspec's, without its min_tail filter
    out, s = [], 1
    while s <= minlen:
        out.append((s, min(s + window - 1, minlen)))
        s += step
    return out


for w, s, g in [(100000, 50000, 50000), (10000, 3000, 1000)]:
    for m in (0, 3):
        name = f"{d}/w{w // 1000}k{'.m3' if m else ''}.tsv"
        got = [l.rstrip("\n").split("\t") for l in open(name) if not l.startswith("#")]
        wins = make_windows(npos, w, s)
        diff = 0
        if len(got) != len(wins):
            print(f"{name}: {len(got)} windows, FastK route {len(wins)}")
            diff += 1
        for t, col in (("c1", 4), ("c2", 5)):
            bins = {}
            for l in open(f"{d}/prof/{t}.g{g}.m{m}.bins"):
                b, n = l.split("\t")
                bins[int(b)] = int(n)
            for (a, e), r in zip(wins, got):
                want = sum(bins.get(b, 0) for b in range((a - 1) // g, (e - 1) // g + 1))
                if (int(r[1]), int(r[2])) != (a - 1, e) or int(r[col]) != want:
                    if diff < 5:
                        print(f"{name} {t} window {a - 1}-{e}: FastK {want}, mmkt {r[1]}-{r[2]} {r[col]}")
                    diff += 1
        print(f"windows {w}/{s} cap {m}: {len(got)} windows, {diff} differ; first: {got[0]}")
        ok &= diff == 0
print("ALL MATCH" if ok else "DIFFERENCES")
sys.exit(0 if ok else 1)
