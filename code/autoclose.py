#!/usr/bin/env python3
"""Close an isolate genome from an assembly graph and its reads with no agent in the loop.

Steps:
  1. Read the GFA. Unique segments: at least --big bp and depth below --max-depth-ratio times the
     length-weighted median depth of segments of that size (repeats sit at 2x and above).
  2. From every unique-segment end, walk through non-unique segments (at most --max-steps steps and
     --max-interior bp of interior sequence) to every reachable unique-segment end. Each exit with its
     paths is one join to test; a path that returns to the same segment is a candidate self-loop.
  3. Test every join with compare_paths.py against all the reads (spelled alternatives, competitive
     alignment, discriminating anchors).
  4. Pair exits: a join is accepted when one path is "supported" from the exit's side; it is used when
     the far exit's own test agrees or the far exit had only that path and no contradiction.
  5. Chain unique segments through accepted joins. A chain that returns to its start is a circle; a
     replicon is "closed" when every join on it is supported by reads, "candidate" when any join is graph
     only, and chains that do not close are written as linear "open" scaffolds.
Outputs in OUT/: replicons.fa (closed and candidate circles, open chains), replicons.tsv, joins.tsv
(every exit, its alternatives and the evidence), and the compare_paths output in OUT/compare/.

Usage: autoclose.py --gfa graph.gfa --out DIR [--long reads.fq.gz ...] [--short R1 R2] [--threads N]
"""
import argparse
import collections
import csv
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
FLIP = {"+": "-", "-": "+"}
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def rc(s):
    return s.translate(COMP)[::-1]


def die(m):
    sys.exit("autoclose.py: " + m)


def read_gfa(path):
    seq, depth, out = {}, {}, collections.defaultdict(list)
    ov = {}
    for line in open(path):
        f = line.rstrip("\n").split("\t")
        if f[0] == "S":
            if f[2] in ("*", ""):
                die("segment %s has no sequence" % f[1])
            seq[f[1]] = f[2].upper()
            tags = dict((t[:2], t[5:]) for t in f[3:] if len(t) > 5)
            if "dp" in tags:
                depth[f[1]] = float(tags["dp"])
            elif "KC" in tags:
                depth[f[1]] = float(tags["KC"]) / max(1, len(f[2]))
            elif "DP" in tags:
                depth[f[1]] = float(tags["DP"])
        elif f[0] == "L":
            m = re.fullmatch(r"(\d+)M", f[5])
            o = int(m.group(1)) if m else 0
            a, b = (f[1], f[2]), (f[3], f[4])
            out[a].append(b)
            out[(b[0], FLIP[b[1]])].append((a[0], FLIP[a[1]]))
            ov[(a, b)] = o
            ov[((b[0], FLIP[b[1]]), (a[0], FLIP[a[1]]))] = o
    for k in out:
        out[k] = sorted(set(out[k]))
    return seq, depth, out, ov


def weighted_median(pairs):
    pairs = sorted(pairs)
    tot = sum(w for v, w in pairs)
    acc = 0
    for v, w in pairs:
        acc += w
        if acc >= tot / 2:
            return v
    return 0


def walk(start, unique, seq, out, max_steps, max_interior, max_paths):
    """Paths leaving oriented step START = (seg, orient), through non-unique segments, to a unique segment."""
    found, stack = [], [([start], 0)]
    while stack and len(found) < max_paths:
        path, interior = stack.pop()
        for nxt in out.get(path[-1], []):
            if nxt[0] in unique:
                found.append(path + [nxt])
                continue
            if len(path) > max_steps or nxt in path:
                continue
            add = len(seq[nxt[0]])
            if interior + add > max_interior:
                continue
            stack.append((path + [nxt], interior + add))
    return found


def fmt(path):
    return ",".join(s + o for s, o in path)


def canon(path):
    """The same join read from either end gets one key."""
    rev = [(s, FLIP[o]) for s, o in reversed(path)]
    return min(fmt(path), fmt(rev))


def spell(path, seq, ov):
    parts = []
    for i, (s, o) in enumerate(path):
        x = seq[s] if o == "+" else rc(seq[s])
        if i:
            x = x[ov.get((path[i - 1], (s, o)), 0):]
        parts.append(x)
    return "".join(parts)


def decide(paths, rows, min_long, dominance):
    """Index of the alternative the reads choose, or None.

    Long molecules decide first: one alternative with at least MIN_LONG supporting long molecules and DOMINANCE
    times the long support of every other. Otherwise read pairs decide on the same dominance rule over the
    combined score-margin support. Exclusive alignments and ties never decide.
    """
    if len(paths) < 2:
        return None
    def num(r, k):
        try:
            return int(r.get(k) or 0)
        except ValueError:
            return 0
    for keys, floor in ((("long_support",), min_long), (("long_support", "pair_support"), min_long)):
        sc = [sum(num(r, k) for k in keys) for r in rows]
        best = max(range(len(sc)), key=lambda i: sc[i])
        rest = max([sc[i] for i in range(len(sc)) if i != best] or [0])
        if sc[best] >= floor and sc[best] >= dominance * rest:
            return best
    return None


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--gfa", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--long", nargs="*", default=[])
    ap.add_argument("--short", nargs=2, default=None)
    ap.add_argument("--preset", default="map-hifi")
    ap.add_argument("--big", type=int, default=10000)
    ap.add_argument("--max-depth-ratio", type=float, default=1.6)
    ap.add_argument("--max-steps", type=int, default=30)
    ap.add_argument("--max-interior", type=int, default=60000)
    ap.add_argument("--max-paths", type=int, default=12)
    ap.add_argument("--flank", type=int, default=20000)
    ap.add_argument("--min-circle", type=int, default=1000,
                    help="shortest self-linked segment tested as a circle of its own")
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--reuse-compare", action="store_true",
                    help="reuse OUT/compare/summary.tsv from an earlier run instead of realigning")
    ap.add_argument("--min-long", type=int, default=2, help="long molecules needed to decide by long reads")
    ap.add_argument("--dominance", type=float, default=4.0,
                    help="support ratio over the next alternative needed to decide")
    a = ap.parse_args()
    if not a.long and not a.short and not a.reuse_compare:
        die("give --long and/or --short reads")
    os.makedirs(a.out, exist_ok=True)
    seq, depth, out, ov = read_gfa(a.gfa)
    big = [s for s in seq if len(seq[s]) >= a.big]
    if not big:
        die("no segment of %d bp or more" % a.big)
    med = weighted_median([(depth.get(s, 0), len(seq[s])) for s in big]) if depth else 0
    unique = set(s for s in big if not depth or depth.get(s, 0) <= a.max_depth_ratio * med)
    # A segment whose only link is to itself is a circle on its own (often a multi-copy plasmid). Its depth
    # says copy number, not that it is a repeat inside another replicon, so it is tested whatever its depth.
    for s_id in seq:
        if len(seq[s_id]) >= a.min_circle and out.get((s_id, "+")) == [(s_id, "+")] \
                and out.get((s_id, "-")) == [(s_id, "-")]:
            unique.add(s_id)
    # joins from every unique exit
    exits = {}
    alts_rows, seen_alt = [], {}
    for s in sorted(unique):
        for o in "+-":
            ex = (s, o)  # leaving s in orientation o means its right end when +, left end when -
            paths = walk(ex, unique, seq, out, a.max_steps, a.max_interior, a.max_paths)
            exits[ex] = paths
            jname = "%s%s" % (s, "R" if o == "+" else "L")
            for i, p in enumerate(paths):
                alts_rows.append((jname, "p%d" % (i + 1), fmt(p)))
    alts = os.path.join(a.out, "alts.tsv")
    with open(alts, "w") as o:
        for r in alts_rows:
            o.write("\t".join(r) + "\n")
    status = {}
    if alts_rows and not (a.reuse_compare and os.path.exists(os.path.join(a.out, "compare", "summary.tsv"))):
        cmd = [sys.executable, "-I", os.path.join(HERE, "compare_paths.py"), "--gfa", a.gfa, "--alts", alts,
               "--out", os.path.join(a.out, "compare"), "--flank", str(a.flank), "--threads", str(a.threads),
               "--preset", a.preset]
        if a.long:
            cmd += ["--long"] + a.long
        if a.short:
            cmd += ["--short"] + a.short
        r = subprocess.run(cmd, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, universal_newlines=True)
        if r.returncode:
            die("compare_paths failed:\n" + r.stderr[-2000:])
    if alts_rows:
        for row in csv.DictReader(open(os.path.join(a.out, "compare", "summary.tsv")), delimiter="\t"):
            status[(row["join"], row["path"])] = row
    # choose per exit
    choice = {}
    with open(os.path.join(a.out, "joins.tsv"), "w") as o:
        o.write("exit\tn_paths\tchosen_path\tevidence\tlong_support\tpair_support\talternatives\n")
        for ex, paths in exits.items():
            jname = "%s%s" % (ex[0], "R" if ex[1] == "+" else "L")
            rows = [status.get((jname, fmt(p)), {}) for p in paths]
            pick = decide(paths, rows, a.min_long, a.dominance)
            if pick is not None:
                p, r = paths[pick], rows[pick]
                choice[ex] = (p, "supported")
            elif len(paths) == 1:
                p, r = paths[0], rows[0]
                try:
                    span1 = int(r.get("long_span_single") or 0)
                except ValueError:
                    span1 = 0
                # the graph offers one way out; it counts as read-supported when molecules span it
                choice[ex] = (p, "supported" if span1 >= a.min_long else "graph only")
            else:
                p, r = None, {}
            alts_txt = "; ".join("%s=%s" % (fmt(pp), rr.get("status", "-")) for pp, rr in zip(paths, rows))
            o.write("%s\t%d\t%s\t%s\t%s\t%s\t%s\n" % (
                jname, len(paths), fmt(p) if p else "", choice.get(ex, (None, "open"))[1],
                r.get("long_support", ""), r.get("pair_support", ""), alts_txt))
    # accept a join when both ends agree, or the far end did not contradict it
    accepted = {}
    for ex, (p, ev) in choice.items():
        far_seg, far_o = p[-1]
        far_exit = (far_seg, FLIP[far_o])
        back = choice.get(far_exit)
        rev = [(s, FLIP[o]) for s, o in reversed(p)]
        if back and fmt(back[0]) != fmt(rev):
            continue
        evs = {ev, back[1] if back else ev}
        accepted[ex] = (p, "supported" if evs == {"supported"} else "graph only")
    # chain
    used, replicons = set(), []
    for s in sorted(unique, key=lambda x: -len(seq[x])):
        if s in used:
            continue
        chain, joins = [(s, "+")], []
        used.add(s)
        circular = False
        while True:
            last = chain[-1]
            nx = accepted.get(last)
            if not nx:
                break
            p, ev = nx
            joins.append(ev)
            tgt = p[-1]
            if tgt[0] == s:
                circular = tgt == (s, "+")
                chain.extend(p[1:-1])
                chain.append(("__close__", ev))
                break
            if tgt[0] in used:
                break
            chain.extend(p[1:])
            used.add(tgt[0])
        if not circular:
            # extend leftwards from s
            left = accepted.get((s, "-"))
            while left:
                p, ev = left
                tgt = p[-1]
                if tgt[0] in used:
                    break
                ext = [(x, FLIP[o]) for x, o in reversed(p[1:])]
                chain = ext + chain
                joins.insert(0, ev)
                used.add(tgt[0])
                left = accepted.get((tgt[0], tgt[1]))
        steps = [c for c in chain if c[0] != "__close__"]
        sq = spell(steps, seq, ov)
        if circular:
            # remove the closing overlap once
            k = ov.get((steps[-1], steps[0]), 0)
            sq = sq[:len(sq) - k] if k else sq
        state = ("closed" if circular and all(j == "supported" for j in joins) else
                 "candidate" if circular else "open")
        replicons.append((state, steps, joins, sq))
    with open(os.path.join(a.out, "replicons.fa"), "w") as fa, open(os.path.join(a.out, "replicons.tsv"), "w") as t:
        t.write("name\tstate\tlength\tjoins_supported\tjoins_graph_only\tpath\n")
        for i, (state, steps, joins, sq) in enumerate(replicons, 1):
            name = "r%d_%s" % (i, state)
            fa.write(">%s length=%d\n%s\n" % (name, len(sq), sq))
            t.write("%s\t%s\t%d\t%d\t%d\t%s\n" % (name, state, len(sq), joins.count("supported"),
                                                 joins.count("graph only"), fmt(steps)))
    print(open(os.path.join(a.out, "replicons.tsv")).read(), end="")


if __name__ == "__main__":
    main()
