"""Post-freeze field and Cauchy witnesses, derived from the verified graph."""
import csv
import sys
from collections import defaultdict
from itertools import combinations
from pathlib import Path

DATA = Path(__file__).resolve().parent / "data"
I = 0x8421


def read(name):
    with (DATA / name).open() as f:
        for line in f:
            yield tuple(map(int, line.split()))


def times(a, b):
    value = 0
    for j in range(4):
        for i in range(4):
            if b >> (4*j+i) & 1:
                value ^= ((a >> (4*i)) & 15) << (4*j)
    return value


def field(row):
    elements = {0}
    for a in row:
        elements |= {x ^ a for x in elements}
    assert len(elements) == 16 and I in elements
    inv = {}
    for a in elements:
        for b in elements:
            c = times(a, b)
            assert c == times(b, a) and c in elements
            if c == I:
                inv[a] = b
    assert inv.keys() == elements - {0}
    return elements, inv


def main():
    if not __debug__:
        raise SystemExit("Run without -O")
    frames = {(n-2, i): a for n, i, *a in read("frames.txt")}
    rows = {(g, i, v): b for g, i, v, *b in read("rows.txt")}
    groups = defaultdict(set)
    for g, i, u, v in read("edges.txt"):
        assert u < v
        groups[g, i].add((u, v))
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(("g", "id", "edges", "triangles", "x", "vertices", "z"))
    for (g, i), edges in sorted(groups.items()):
        endpoints = {u for e in edges for u in e}
        triangles = [t for t in combinations(sorted(endpoints), 3)
                     if set(combinations(t, 2)) <= edges]
        core = sorted({u for t in triangles for u in t} if g == 8 else endpoints)
        assert len(core) == 15-g and set(combinations(core, 2)) <= edges
        a = frames[g, i]
        elements, inv = field(a)
        x = [inv[m] for m in a]
        assert x[0] == I and len(set(x)) == len(x) == g
        poles = []
        for u in core:
            b = rows[g, i, u]
            assert len(b) == g and set(b) <= elements
            matches = [z for z in elements - set(x) - {0}
                       if all(times(y ^ z, block) == I ^ z for y, block in zip(x, b))]
            assert len(matches) == 1
            poles.extend(matches)
        assert set(x) | set(poles) | {0} == elements
        out.writerow([g, i, len(edges), len(triangles)] +
                     [" ".join(map(str, seq)) for seq in (x, core, poles)])


if __name__ == "__main__":
    main()
