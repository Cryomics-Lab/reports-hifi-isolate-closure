#!/usr/bin/env python3
"""Compare alternative oriented graph paths at each open join against all supplied reads.

For every join, each alternative is an oriented path of GFA segments whose first and last segments are the
unique flanks, e.g. "5+,41+,9-". The script spells each alternative (the last FLANK bp of the first segment,
the interior segments in full, the first FLANK bp of the last segment; link overlaps removed), aligns every
supplied read to all alternatives of all joins at once with minimap2, and scores molecules:

  boundary covered  for a long read: one aligned block (no deletion) crosses the boundary and the alignment
                    has at least MIN_ANCHOR aligned bases on each side, with no deletion or insertion of
                    MAX_INDEL bp or more within MIN_ANCHOR of it;
                    for a pair: the two mates sit on the same alternative in forward-reverse orientation
                    with a fragment no longer than MAX_INSERT, and each boundary lies either inside one
                    mate's aligned block under the same rule, or in the unaligned gap between the mates with
                    at least MIN_ANCHOR aligned bases of the fragment on each side;
  spanning          every boundary of the alternative is covered;
  supports          spanning on that alternative, and its alignment score (AS; for a pair, the sum over both
                    mates) beats its best score on every other alternative of the same join by MARGIN or more;
  span (single)     for a join with one alternative, molecules that span it; this shows the join is present in
                    the reads, not that it beats a rival, and is reported in its own columns;
  exclusive         spanning on that alternative and not aligned to any other alternative of the join at all:
                    reported separately, because no score was measured to compare against;
  tie               spanning, but within MARGIN of another alternative: uninformative.

A join with a single alternative is reported as untested: support means beating a competitor.
It also lists discriminating anchors (every K-mer that crosses a boundary of one alternative and occurs in
no other alternative of the same join, either strand) and counts reads that contain each one exactly.

All inputs are read in full; nothing is subsampled. Alignments are streamed, one read at a time.
Outputs in OUT/:
  alternatives.fa   the spelled alternatives, named JOIN|ALT
  boundaries.tsv    boundary coordinates in each spelled alternative
  molecules.tsv     one row per molecule and join it reached: AS per alternative (* = spanning) and the call
  anchors.tsv       each discriminating anchor and the reads containing it
  summary.tsv       per join and alternative: supporting long molecules and pairs, ties, anchor reads, status
                    (supported / contradicted / open / untested; "exclusive only" or "rival exclusive only"
                    when the only spanning evidence is exclusive alignment, never counted as support)

Usage:
  compare_paths.py --gfa graph.gfa --alts alts.tsv --out DIR [--long reads.fq.gz ...]
                   [--short R1.fq.gz R2.fq.gz] [--preset map-hifi] [--threads 8]
alts.tsv: three tab-separated columns per line, join, alternative, path; lines starting with # are skipped.
Requires minimap2 and gzip on PATH; Python 3.6 or later, standard library only. Exits non-zero on bad input
or a failed tool.
"""
import argparse
import collections
import gzip
import os
import re
import subprocess
import sys

COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")
CIG = re.compile(r"(\d+)([MIDNSHP=X])")


def die(msg):
    sys.exit("compare_paths.py: " + msg)


def rc(s):
    return s.translate(COMP)[::-1]


def read_gfa(path):
    seq, links = {}, {}
    flip = {"+": "-", "-": "+"}
    for n, line in enumerate(open(path), 1):
        f = line.rstrip("\n").split("\t")
        if f[0] == "S":
            if len(f) < 3 or f[2] in ("*", ""):
                die("%s line %d: segment without sequence; use the assembler's segment FASTA" % (path, n))
            seq[f[1]] = f[2].upper()
        elif f[0] == "L":
            if len(f) < 6 or f[2] not in "+-" or f[4] not in "+-":
                die("%s line %d: malformed L line" % (path, n))
            m = re.fullmatch(r"(\d+)M", f[5])
            if f[5] != "*" and not m:
                die("%s line %d: link overlap %s is not a plain match" % (path, n, f[5]))
            ov = int(m.group(1)) if m else 0
            links[(f[1], f[2], f[3], f[4])] = ov
            links[(f[3], flip[f[4]], f[1], flip[f[2]])] = ov
    if not seq:
        die("%s: no segments" % path)
    return seq, links


def parse_path(text, where):
    steps = []
    for tok in text.split(","):
        tok = tok.strip()
        if len(tok) < 2 or tok[-1] not in "+-":
            die("%s: bad path step %r; write the segment id then + or -" % (where, tok))
        steps.append((tok[:-1], tok[-1]))
    if len(steps) < 2:
        die("%s: a path needs at least the two flank segments" % where)
    return steps


def spell(steps, seq, links, flank, warn, where):
    parts = []
    for i, (sid, o) in enumerate(steps):
        if sid not in seq:
            die("%s: segment %s is not in the GFA" % (where, sid))
        s = seq[sid] if o == "+" else rc(seq[sid])
        if i:
            key = (steps[i - 1][0], steps[i - 1][1], sid, o)
            if key in links:
                s = s[links[key]:]
            else:
                warn.append("%s: no graph link %s%s -> %s%s; spelled with no overlap" % (where, key[0], key[1], sid, o))
        parts.append(s)
    pieces = [parts[0][-flank:]] + parts[1:-1] + [parts[-1][:flank]]
    bounds, pos = [], 0
    for p in pieces[:-1]:
        pos += len(p)
        bounds.append(pos)
    return "".join(pieces), bounds


def blocks(tstart, cigar):
    """Aligned target blocks [(start, end)] and indels [(target_pos, length, op)] of one alignment."""
    out, indels, t = [], [], tstart
    for n, op in CIG.findall(cigar):
        n = int(n)
        if op in "M=X":
            if out and out[-1][1] == t:
                out[-1] = (out[-1][0], t + n)
            else:
                out.append((t, t + n))
            t += n
        elif op in "DN":
            indels.append((t, n, op))
            t += n
        elif op == "I":
            indels.append((t, n, op))
    return out, indels


def boundary_in_block(b, blks, indels, anchor, max_indel):
    """True when the alignment really anchors boundary b.

    b must lie strictly inside one aligned block (a deletion or skipped region across b does not count), and
    walking outward from b in each direction must reach ANCHOR aligned target bases before meeting an indel
    of MAX_INDEL bp or more (smaller indels are crossed; their deleted bases are not counted as aligned).
    Any indel of MAX_INDEL or more that overlaps the window [b - ANCHOR, b + ANCHOR] fails the test.
    """
    if not any(s < b < e for s, e in blks):
        return False
    for p, n, op in indels:
        if n >= max_indel:
            lo, hi = (p, p + n) if op in "DN" else (p, p + 1)
            if lo < b + anchor and hi > b - anchor:
                return False
    big = [p for p, n, op in indels if n >= max_indel]
    stop_left = max([p + n for p, n, op in indels if n >= max_indel and p + n <= b] or [-1])
    stop_right = min([p for p in big if p >= b] or [float("inf")])
    left = sum(max(0, min(e, b) - max(s, stop_left)) for s, e in blks if s < b)
    right = sum(max(0, min(e, stop_right) - max(s, b)) for s, e in blks if e > b)
    return left >= anchor and right >= anchor


class Tally:
    def __init__(self, joins, margin, out_rows):
        self.joins, self.margin, self.rows = joins, margin, out_rows
        self.count = collections.Counter()
        self.molecules = 0

    def add(self, kind, mol, per_rec):
        """per_rec: {record: (AS, spanning)} for one molecule; decide each join it reached."""
        self.molecules += 1
        for join, alts in self.joins.items():
            names = ["%s|%s" % (join, a) for a in alts]
            if not any(n in per_rec for n in names):
                continue
            sc = {n: per_rec.get(n, (None, False)) for n in names}
            spanning = [n for n in names if sc[n][1]]
            if len(alts) < 2:
                c = "untested"
                if spanning:
                    c = "spans the only alternative"
                    self.count[(join, alts[0], kind + "_span1")] += 1
            elif not spanning:
                c = "not spanning"
            else:
                top = max(spanning, key=lambda n: sc[n][0])
                others = [sc[n][0] for n in names if n != top and sc[n][0] is not None]
                if not others:
                    c = "exclusive " + top.split("|", 1)[1]
                    self.count[(join, top.split("|", 1)[1], kind + "_excl")] += 1
                elif all(sc[top][0] - o >= self.margin for o in others):
                    c = "supports " + top.split("|", 1)[1]
                    self.count[(join, top.split("|", 1)[1], kind)] += 1
                else:
                    c = "tie"
                    for n in spanning:
                        self.count[(join, n.split("|", 1)[1], kind + "_tie")] += 1
            cells = " ".join("%s:%s%s" % (n.split("|", 1)[1], "-" if sc[n][0] is None else sc[n][0],
                                          "*" if sc[n][1] else "") for n in names)
            self.rows.write("%s\t%s\t%s\t%s\t%s\n" % (join, kind, mol, cells, c))


def stream(cmd):
    p = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True)
    return p


def finish(p, cmd):
    err = p.stderr.read()
    if p.wait():
        die("command failed (%d): %s\n%s" % (p.returncode, " ".join(cmd), err[-2000:]))


def score_long(cmd, info, a, tally, paf_copy):
    p = stream(cmd)
    cur, per = None, {}
    with open(paf_copy, "w") as keep:
        for line in p.stdout:
            keep.write(line)
            f = line.rstrip("\n").split("\t")
            q = f[0]
            if q != cur:
                if cur is not None:
                    tally.add("long", cur, per)
                cur, per = q, {}
            tags = dict((t[:2], t[5:]) for t in f[12:] if len(t) > 5 and t[2] == ":")
            if "cg" not in tags:
                die("PAF line without cg:Z; minimap2 must run with -c")
            rec, ts = f[5], int(f[7])
            blks, indels = blocks(ts, tags["cg"])
            sc = int(tags.get("AS", f[9]))
            span = all(boundary_in_block(b, blks, indels, a.min_anchor_long, a.max_indel)
                       for b in info[rec]["bounds"])
            old = per.get(rec)
            if old is None or (span, sc) > (old[1], old[0]):
                per[rec] = (sc, span)
        if cur is not None:
            tally.add("long", cur, per)
    finish(p, cmd)


def pair_on_record(m1, m2, bounds, a):
    """Best (AS, spanning) for one pair on one record, over the mates' placements there."""
    best = None
    for x in m1:
        for y in m2:
            if x["rev"] == y["rev"]:
                continue
            fwd, rev = (x, y) if not x["rev"] else (y, x)
            start, end = fwd["start"], rev["end"]
            if start > rev["start"] or end - start > a.max_insert or end <= start:
                continue
            sc = x["AS"] + y["AS"]
            span = True
            for b in bounds:
                inside = [m for m in (fwd, rev) if m["start"] < b < m["end"]]
                if inside:
                    if not any(boundary_in_block(b, m["blks"], m["indels"], a.min_anchor_short, a.max_indel)
                               for m in inside):
                        span = False
                        break
                elif fwd["end"] <= b <= rev["start"]:
                    if fwd["end"] - fwd["start"] < a.min_anchor_short or rev["end"] - rev["start"] < a.min_anchor_short:
                        span = False
                        break
                else:
                    span = False
                    break
            if best is None or (span, sc) > (best[1], best[0]):
                best = (sc, span)
    return best


def score_short(cmd, info, a, tally):
    p = stream(cmd)
    cur, mates = None, None

    def flush():
        per = {}
        for rec, m in mates.items():
            if m[1] and m[2]:
                r = pair_on_record(m[1], m[2], info[rec]["bounds"], a)
                if r:
                    per[rec] = r
            else:
                one = m[1] or m[2]
                per[rec] = (max(x["AS"] for x in one), False)
        if per:
            tally.add("pair", cur, per)

    for line in p.stdout:
        if line.startswith("@"):
            continue
        f = line.split("\t", 12)
        flag = int(f[1])
        q = f[0]
        if q != cur:
            if cur is not None:
                flush()
            cur, mates = q, collections.defaultdict(lambda: {1: [], 2: []})
        if flag & 4 or f[2] == "*":
            continue
        sc = 0
        for t in f[11:]:
            for tag in t.split("\t"):
                if tag.startswith("AS:i:"):
                    sc = int(tag[5:])
        blks, indels = blocks(int(f[3]) - 1, f[5])
        mates[f[2]][1 if flag & 64 else 2].append(
            dict(AS=sc, rev=bool(flag & 16), start=blks[0][0], end=blks[-1][1], blks=blks, indels=indels))
    if cur is not None:
        flush()
    finish(p, cmd)


def anchors_for(joins, info, k):
    out = []
    for join, alts in joins.items():
        if len(alts) < 2:
            continue
        kmers = {}
        for a in alts:
            s = info["%s|%s" % (join, a)]["seq"]
            kmers[a] = set(s[i:i + k] for i in range(len(s) - k + 1))
        for a in alts:
            d = info["%s|%s" % (join, a)]
            other = set()
            for b in alts:
                if b != a:
                    other |= kmers[b]
            for bi, b in enumerate(d["bounds"]):
                for i in range(max(0, b - k + 1), min(b, len(d["seq"]) - k + 1)):
                    km = d["seq"][i:i + k]
                    if "N" not in km and km not in other and rc(km) not in other:
                        out.append((join, a, bi + 1, km))
    return out


def count_anchors(anchors, files, workdir):
    """Reads containing each anchor, either strand. grep -F prefilters sequence lines; Python counts."""
    pats = set()
    for j, a, b, km in anchors:
        pats.update((km, rc(km)))
    hits = collections.Counter()
    if not pats:
        return hits
    k = len(next(iter(pats)))
    pf = os.path.join(workdir, "anchor_patterns.txt")
    with open(pf, "w") as o:
        o.write("\n".join(sorted(pats)) + "\n")
    for fn in files:
        src = ["gzip", "-dc", fn] if fn.endswith(".gz") else ["cat", fn]
        p1 = subprocess.Popen(src, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        p2 = subprocess.Popen(["awk", "NR % 4 == 2"], stdin=p1.stdout, stdout=subprocess.PIPE)
        p1.stdout.close()
        p3 = subprocess.Popen(["grep", "-F", "-f", pf], stdin=p2.stdout, stdout=subprocess.PIPE,
                              universal_newlines=True)
        p2.stdout.close()
        for line in p3.stdout:
            s = line.strip().upper()
            for km in set(s[i:i + k] for i in range(len(s) - k + 1)) & pats:
                hits[km] += 1
        r3, r2, r1 = p3.wait(), p2.wait(), p1.wait()
        if r1 or r2 or r3 > 1:
            die("anchor scan of %s failed (%s %d, awk %d, grep %d): %s"
                % (fn, src[0], r1, r2, r3, p1.stderr.read().decode()[-500:]))
    return hits


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--gfa", required=True)
    ap.add_argument("--alts", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--long", nargs="*", default=[])
    ap.add_argument("--short", nargs=2, default=None)
    ap.add_argument("--preset", default="map-hifi", help="minimap2 preset for long reads (map-hifi, map-ont)")
    ap.add_argument("--flank", type=int, default=20000, help="bp of each unique flank to include (default 20000)")
    ap.add_argument("--min-anchor-long", type=int, default=500)
    ap.add_argument("--min-anchor-short", type=int, default=20)
    ap.add_argument("--max-indel", type=int, default=50, help="an indel this long near a boundary voids coverage")
    ap.add_argument("--max-insert", type=int, default=1000, help="longest fragment accepted for a pair")
    ap.add_argument("--margin", type=int, default=20, help="AS margin a molecule needs over every other alternative")
    ap.add_argument("--k", type=int, default=41, help="discriminating anchor length")
    ap.add_argument("--no-anchors", action="store_true", help="skip the exact-anchor scan")
    ap.add_argument("--threads", type=int, default=8)
    a = ap.parse_args()
    if not a.long and not a.short:
        die("give --long and/or --short reads")
    for fn in [a.gfa, a.alts] + a.long + (a.short or []):
        if not os.path.isfile(fn) or os.path.getsize(fn) == 0:
            die("missing or empty input: %s" % fn)
    if a.short and os.path.abspath(a.short[0]) == os.path.abspath(a.short[1]):
        die("--short needs two different files")
    os.makedirs(a.out, exist_ok=True)
    seq, links = read_gfa(a.gfa)
    joins, info, warn = collections.OrderedDict(), {}, []
    for n, line in enumerate(open(a.alts), 1):
        if not line.strip() or line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 3:
            die("%s line %d: need join, alternative, path separated by tabs" % (a.alts, n))
        j, alt, path = f[:3]
        where = "%s line %d" % (a.alts, n)
        if "|" in j or "|" in alt or not j or not alt:
            die("%s: join and alternative names must be non-empty and contain no |" % where)
        if alt in joins.get(j, []):
            die("%s: alternative %s given twice for join %s" % (where, alt, j))
        s, bounds = spell(parse_path(path, where), seq, links, a.flank, warn, where)
        joins.setdefault(j, []).append(alt)
        info["%s|%s" % (j, alt)] = dict(seq=s, bounds=bounds, path=path)
    if not joins:
        die("%s: no alternatives" % a.alts)
    seqs = collections.defaultdict(list)
    for name, d in info.items():
        seqs[(name.split("|")[0], d["seq"])].append(name)
    for (j, s), names in seqs.items():
        if len(names) > 1:
            die("join %s: alternatives %s spell the same sequence" % (j, ", ".join(names)))
    for j, alts in joins.items():
        if len(alts) < 2:
            warn.append("join %s has one alternative; it is reported untested" % j)
    fa = os.path.join(a.out, "alternatives.fa")
    with open(fa, "w") as o:
        for name, d in info.items():
            o.write(">%s\n%s\n" % (name, d["seq"]))
    with open(os.path.join(a.out, "boundaries.tsv"), "w") as o:
        o.write("record\tpath\tlength\tboundaries\n")
        for name, d in info.items():
            o.write("%s\t%s\t%d\t%s\n" % (name, d["path"], len(d["seq"]), ",".join(map(str, d["bounds"]))))
    sec = ["--secondary=yes", "-N", "50", "-p", "0.1"]
    with open(os.path.join(a.out, "molecules.tsv"), "w") as rows:
        rows.write("join\tkind\tmolecule\tAS_per_alternative(*=spanning)\tcall\n")
        tally = Tally(joins, a.margin, rows)
        if a.long:
            cmd = ["minimap2", "-t", str(a.threads), "-c", "-x", a.preset] + sec + [fa] + a.long
            score_long(cmd, info, a, tally, os.path.join(a.out, "long_vs_alternatives.paf"))
        if a.short:
            cmd = ["minimap2", "-t", str(a.threads), "-ax", "sr"] + sec + [fa] + a.short
            score_short(cmd, info, a, tally)
    anchor_reads = collections.Counter()
    if not a.no_anchors:
        anchors = anchors_for(joins, info, a.k)
        hits = count_anchors(anchors, a.long + (a.short or []), a.out)
        with open(os.path.join(a.out, "anchors.tsv"), "w") as o:
            o.write("join\talternative\tboundary\tanchor\treads_containing\n")
            for j, alt, b, km in anchors:
                n = hits.get(km, 0) + (hits.get(rc(km), 0) if rc(km) != km else 0)
                o.write("%s\t%s\t%d\t%s\t%d\n" % (j, alt, b, km, n))
                anchor_reads[(j, alt, b)] = max(anchor_reads[(j, alt, b)], n)
    c = tally.count
    with open(os.path.join(a.out, "summary.tsv"), "w") as o:
        o.write("join\talternative\tpath\tlong_support\tlong_exclusive\tlong_ties\tpair_support\tpair_exclusive"
                "\tpair_ties\tboundaries_with_anchor_reads\tmax_anchor_reads\tstatus\tlong_span_single\tpair_span_single\n")
        for j, alts in joins.items():
            sup = {x: c[(j, x, "long")] + c[(j, x, "pair")] for x in alts}
            for alt in alts:
                nb = len(info["%s|%s" % (j, alt)]["bounds"])
                ab = [b for b in range(1, nb + 1) if anchor_reads[(j, alt, b)] > 0]
                mx = max([anchor_reads[(j, alt, b)] for b in range(1, nb + 1)] or [0])
                others = max([sup[x] for x in alts if x != alt] or [0])
                excl = {x: c[(j, x, "long_excl")] + c[(j, x, "pair_excl")] for x in alts}
                oexcl = max([excl[x] for x in alts if x != alt] or [0])
                if len(alts) < 2:
                    st = "untested"
                elif sup[alt] and not others:
                    st = "supported"
                elif others and not sup[alt]:
                    st = "contradicted"
                elif sup[alt] or others:
                    st = "open"
                elif excl[alt] and not oexcl:
                    st = "exclusive only"
                elif oexcl and not excl[alt]:
                    st = "rival exclusive only"
                else:
                    st = "open"
                o.write("%s\t%s\t%s\t%d\t%d\t%d\t%d\t%d\t%d\t%s\t%d\t%s\t%d\t%d\n" % (
                    j, alt, info["%s|%s" % (j, alt)]["path"], c[(j, alt, "long")], c[(j, alt, "long_excl")],
                    c[(j, alt, "long_tie")], c[(j, alt, "pair")], c[(j, alt, "pair_excl")], c[(j, alt, "pair_tie")],
                    "%d/%d" % (len(ab), nb), mx, st, c[(j, alt, "long_span1")], c[(j, alt, "pair_span1")]))
    for w in warn:
        print("warning: " + w, file=sys.stderr)
    print(open(os.path.join(a.out, "summary.tsv")).read(), end="")


if __name__ == "__main__":
    main()
