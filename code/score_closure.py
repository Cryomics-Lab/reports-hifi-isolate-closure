#!/usr/bin/env python3
"""Score autoclose replicons against a finished reference genome, after closure has finished.

Each reference sequence of at least --min-len bp is matched to the replicon that covers most of it
(minimap2 -x asm5 -c, primary and secondary hits). It counts as:
  closed_correct   the replicon is a circle ("closed" state), covers >= 99.5% of the reference and the
                   reference covers >= 99.5% of it, and its length is within 0.5% of the reference's:
                   the topology is right (the length test rejects duplicated repeats and dimer circles,
                   which the coverage tests cannot see);
  closed_wrong     a "closed" circle matched to this reference that fails any of these tests;
  candidate_ok     the same tests passed by a "candidate" circle (some join graph-only);
  open             no circle passes; the largest share of the reference in one replicon is reported.
Base accuracy is a separate claim: the identity column reports it and is not part of the call.
Usage: score_closure.py replicons.fa replicons.tsv reference.fa > score.tsv
"""
import collections
import subprocess
import sys

rep_fa, rep_tsv, ref_fa = sys.argv[1:4]
MIN = 1000
state = {}
for line in open(rep_tsv):
    f = line.rstrip("\n").split("\t")
    if f[0] != "name":
        state[f[0]] = (f[1], int(f[2]))
ref_len = collections.OrderedDict()
name = None
for line in open(ref_fa):
    if line.startswith(">"):
        name = line[1:].split()[0]
        ref_len[name] = 0
    else:
        ref_len[name] += len(line.strip())
p = subprocess.run(["minimap2", "-x", "asm5", "-c", "--secondary=yes", "-N", "20", ref_fa, rep_fa],
                   stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True)
if p.returncode:
    sys.exit(p.stderr)
cov = collections.defaultdict(lambda: [[], [], 0, 0])  # (ref, query) -> ref intervals, query intervals, match, block
for line in p.stdout.splitlines():
    f = line.split("\t")
    q, r = f[0], f[5]
    c = cov[(r, q)]
    c[0].append((int(f[7]), int(f[8])))
    c[1].append((int(f[2]), int(f[3])))
    c[2] += int(f[9])
    c[3] += int(f[10])


def union(iv):
    tot, cs, ce = 0, -1, -1
    for s, e in sorted(iv):
        if s > ce:
            tot += max(0, ce - cs)
            cs, ce = s, e
        else:
            ce = max(ce, e)
    return tot + max(0, ce - cs)


print("reference\tlength\tbest_replicon\treplicon_state\treplicon_length\tref_covered\treplicon_covered"
      "\tidentity\tcall")
for r, L in ref_len.items():
    if L < MIN:
        continue
    best = None
    for (rr, q), c in cov.items():
        if rr != r:
            continue
        rc = union(c[0]) / L
        qc = union(c[1]) / state[q][1]
        ident = c[2] / c[3] if c[3] else 0
        key = (rc, qc)
        if best is None or key > best[0]:
            best = (key, q, rc, qc, ident)
    if not best:
        print("%s\t%d\t-\t-\t-\t0\t0\t0\topen" % (r, L))
        continue
    _, q, rc, qc, ident = best
    st = state[q][0]
    good = rc >= 0.995 and qc >= 0.995 and abs(state[q][1] / L - 1) <= 0.005
    call = ("closed_correct" if st == "closed" and good else "closed_wrong" if st == "closed" else
            "candidate_ok" if st == "candidate" and good else "open")
    print("%s\t%d\t%s\t%s\t%d\t%.4f\t%.4f\t%.5f\t%s" % (r, L, q, st, state[q][1], rc, qc, ident, call))
