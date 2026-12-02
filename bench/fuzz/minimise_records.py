#!/usr/bin/env python3
"""Shrinks a FASTA/FASTQ input to fewer/shorter records while a check
command still fails, for minimising fuzz failures.

    bench/fuzz/minimise_records.py IN.fa OUT.fa -- CHECK_CMD...

CHECK_CMD is run (in OUT's directory) with the candidate written to OUT;
exit status 0 means "still shows the bug". Records are removed in halving
chunks, then each kept record is shortened from both ends.
"""

import subprocess
import sys


def parse(data):
    if data.startswith(b"@"):
        lines = data.split(b"\n")
        return "fq", [(lines[i], lines[i + 1], lines[i + 3]) for i in range(0, len(lines) - 3, 4)]
    recs = []
    for ln in data.split(b"\n"):
        if ln.startswith(b">"):
            recs.append([ln, b""])
        elif recs:
            recs[-1][1] += ln
    return "fa", [(h, s, None) for h, s in recs]


def render(kind, recs):
    if kind == "fq":
        return b"".join(b"%s\n%s\n+\n%s\n" % (h, s, q) for h, s, q in recs)
    return b"".join(b"%s\n%s\n" % (h, s) for h, s, _ in recs)


def main():
    i = sys.argv.index("--")
    src, out, cmd = sys.argv[1], sys.argv[2], sys.argv[i + 1 :]
    kind, recs = parse(open(src, "rb").read())

    def fails(rs):
        with open(out, "wb") as f:
            f.write(render(kind, rs))
        return subprocess.run(cmd, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL).returncode == 0

    assert fails(recs), "the check does not fail on the input"
    n = 2
    while len(recs) >= 2:
        chunk = max(1, len(recs) // n)
        done = False
        for a in range(0, len(recs), chunk):
            cand = recs[:a] + recs[a + chunk :]
            if cand and fails(cand):
                recs, n, done = cand, max(n - 1, 2), True
                break
        if not done:
            if chunk == 1:
                break
            n = min(len(recs), 2 * n)
    # shorten sequences
    for j in range(len(recs)):
        for cut in (0.5, 0.25, 0.1, 0.02):
            while True:
                h, s, q = recs[j]
                d = max(1, int(len(s) * cut))
                if len(s) <= 1:
                    break
                ok = False
                for cand_s, cand_q in ((s[d:], q[d:] if q else q), (s[:-d], q[:-d] if q else q)):
                    cand = recs[:j] + [(h, cand_s, cand_q)] + recs[j + 1 :]
                    if fails(cand):
                        recs, ok = cand, True
                        break
                if not ok:
                    break
    fails(recs)
    print(f"{len(recs)} records, {sum(len(s) for _, s, _ in recs)} bases -> {out}")


if __name__ == "__main__":
    main()
