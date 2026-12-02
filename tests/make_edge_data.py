"""Writes small FASTA/FASTQ inputs with the cases where k-mer counters differ:
non-acgt letters, case, short and empty records, long homopolymers (counts past
FastK's 32767 clip), palindromes, multi-line records, gzip, several files."""
import gzip, random, sys

out = sys.argv[1]
rng = random.Random(20261202)

def rand(n, alphabet="ACGT"):
    return "".join(rng.choice(alphabet) for _ in range(n))

def wrap(s, w=60):
    return "\n".join(s[i:i + w] for i in range(0, len(s), w)) if s else ""

recs = []
recs.append(("mixed_case", rand(5000).lower() + rand(5000)))
recs.append(("n_runs", rand(300) + "N" * 50 + rand(300) + "n" + rand(40) + "NNNN" + rand(500)))
recs.append(("iupac", "".join(rng.choice("ACGTACGTACGTRYKMSWBDHVN.-*") for _ in range(4000))))
recs.append(("short", "ACGT"))
recs.append(("empty", ""))
recs.append(("polyA", "A" * 70000 + "C" + "T" * 40000))
recs.append(("palindromes", "ACGT" * 3000 + "AATT" * 2000 + "GGATCC" * 1000))
recs.append(("repeat", rand(37) * 900))
base = rand(20000)
for i in range(30):  # near-duplicate copies: counts 1..30+
    s = list(base)
    for _ in range(40):
        s[rng.randrange(len(s))] = rng.choice("ACGT")
    recs.append((f"copy{i}", "".join(s)))

with open(f"{out}/edge.fa", "w") as f:
    for name, s in recs:
        f.write(f">{name} some description\n{wrap(s)}\n" if s else f">{name}\n")

with gzip.open(f"{out}/reads.fq.gz", "wt") as f:
    for i in range(4000):
        start = rng.randrange(0, len(base) - 150)
        s = list(base[start:start + rng.randrange(20, 150)])
        if rng.random() < 0.3:
            s[rng.randrange(len(s))] = "N"
        s = "".join(s)
        f.write(f"@r{i}\n{s}\n+\n{'I' * len(s)}\n")

with open(f"{out}/more.fa", "w") as f:
    for i in range(50):
        f.write(f">m{i}\n{wrap(rand(rng.randrange(1, 3000)))}\n")
