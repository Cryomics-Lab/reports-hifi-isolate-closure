#!/usr/bin/env python3
"""Summarise an assembly graph (GFA 1) for junction work.

Usage: gfa_summary.py GRAPH.gfa [--big 20000]

Prints, in this order:
  1. components, with segment count and total length;
  2. one line per segment: length, depth, and the segment ends linked to its
     left (L) and right (R) end;
  3. dead ends of big segments (an end with no link);
  4. for each end of each big segment, the big-segment ends it reaches through
     small segments only, with the cheapest such path. A path's length is the
     sum of the lengths of the small segments crossed; link overlaps are not
     subtracted.

An end is written <segment><L|R>. "5R -> 9L" means leaving segment 5 by its
right end arrives at the left end of segment 9.

Depth is read from a dp:f:, DP:f: or KC:i: tag (KC is divided by length).
Segments without one show depth "na".

Section 4 lists what the graph permits. It is not evidence for a join: every
pairing still needs reads.
"""
import argparse
import collections
import heapq
import re
import sys


def parse(path):
    length, depth, links = {}, {}, []
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if f[0] == "S":
                name, seq = f[1], f[2]
                n = len(seq)
                if seq == "*":
                    m = re.search(r"\tLN:i:(\d+)", line)
                    if not m:
                        sys.exit("segment %s has no sequence and no LN tag: its length is unknown" % name)
                    n = int(m.group(1))
                length[name] = n
                m = re.search(r"\t(?:dp|DP):f:([\d.eE+-]+)", line)
                if m:
                    depth[name] = float(m.group(1))
                else:
                    m = re.search(r"\tKC:i:(\d+)", line)
                    depth[name] = int(m.group(1)) / n if m and n else None
            elif f[0] == "L":
                links.append((f[1], f[2], f[3], f[4]))
    return length, depth, links


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("gfa")
    ap.add_argument("--big", type=int, default=20000, help="segments at least this long are 'big' (default 20000)")
    args = ap.parse_args()
    length, depth, links = parse(args.gfa)
    if not length:
        sys.exit("no S lines found in " + args.gfa)

    flip = {"+": "-", "-": "+"}
    nxt = collections.defaultdict(set)      # oriented segment -> oriented segments that follow it
    ends = collections.defaultdict(set)     # segment end -> segment ends linked to it
    parent = {s: s for s in length}

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for a, ao, b, bo in links:
        if a not in length or b not in length:
            sys.exit("link names a segment with no S line: %s %s" % (a, b))
        nxt[(a, ao)].add((b, bo))
        nxt[(b, flip[bo])].add((a, flip[ao]))
        ea = a + ("R" if ao == "+" else "L")
        eb = b + ("L" if bo == "+" else "R")
        ends[ea].add(eb)
        ends[eb].add(ea)
        parent[find(a)] = find(b)

    comps = collections.defaultdict(list)
    for s in length:
        comps[find(s)].append(s)
    order = sorted(comps.values(), key=lambda c: -sum(length[s] for s in c))
    print("# %d segments, %d bp, %d links, %d components" % (len(length), sum(length.values()), len(links), len(order)))
    for i, c in enumerate(order, 1):
        print("component %d: %d segments, %d bp" % (i, len(c), sum(length[s] for s in c)))

    def dp(s):
        return "na" if depth.get(s) is None else "%.2f" % depth[s]

    print("\n# segments (longest first): name, length, depth, links at L end, links at R end")
    for s in sorted(length, key=lambda s: -length[s]):
        print("%s\t%d\t%s\tL: %s\tR: %s" % (s, length[s], dp(s),
                                             " ".join(sorted(ends[s + "L"])) or "-",
                                             " ".join(sorted(ends[s + "R"])) or "-"))

    big = [s for s in length if length[s] >= args.big]
    bigset = set(big)
    dead = [s + e for s in big for e in "LR" if not ends[s + e]]
    print("\n# big segments (>= %d bp): %d, %d bp; dead ends: %d" % (args.big, len(big), sum(length[s] for s in big), len(dead)))
    print("dead ends: " + (" ".join(sorted(dead)) or "none"))

    def leaving(n):
        return n[0] + ("R" if n[1] == "+" else "L")

    def arriving(n):
        return n[0] + ("L" if n[1] == "+" else "R")

    print("\n# what each big-segment end reaches through small segments only (cheapest path; bp = summed small-segment lengths, overlaps ignored)")
    for s in sorted(big, key=lambda s: -length[s]):
        for o in "+-":
            start = (s, o)
            if not nxt[start]:
                print("%s -> DEAD END" % leaving(start))
                continue
            # Dijkstra over oriented small segments: cost is the summed length of the small
            # segments crossed, so the cheapest route to each big end is the one reported.
            hits, best = {}, {}
            heap = [(0, i, n, (n,)) for i, n in enumerate(sorted(nxt[start]))]
            heapq.heapify(heap)
            tick = len(heap)
            while heap:
                d, _, n, path = heapq.heappop(heap)
                if n[0] in bigset:
                    k = arriving(n)
                    if k not in hits:
                        hits[k] = (d, [p[0] + p[1] for p in path[:-1]])
                    continue
                if n in best and best[n] <= d:
                    continue
                best[n] = d
                for m in sorted(nxt[n]):
                    tick += 1
                    heapq.heappush(heap, (d + length[n[0]], tick, m, path + (m,)))
            if hits:
                print("%s -> %s" % (leaving(start), "; ".join(
                    "%s (via %d bp: %s)" % (k, v[0], ",".join(v[1]) or "direct") for k, v in sorted(hits.items()))))
            else:
                print("%s -> small segments only, no big segment reached" % leaving(start))


if __name__ == "__main__":
    main()
