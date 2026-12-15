"""C7 and the sharpness example. Use the unfiltered, row-major Q7 graph."""
import csv
import sys
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations, permutations
from math import comb
from pathlib import Path

I = 0x8421
DATA = Path(__file__).resolve().parents[1] / "quantum"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def records(path):
    with path.open(encoding="ascii") as stream:
        for line in stream:
            yield tuple(map(int, line.split()))


def four_cliques(edges):
    """Use forward neighborhoods so each output has strictly increasing labels."""
    forward = defaultdict(set)
    for u, v in edges:
        forward[u].add(v)
    for a, b in sorted(edges):
        common = forward[a] & forward[b]
        for c in sorted(common):
            for d in sorted(common & forward[c]):
                yield a, b, c, d


def binary_rank(rows, rr, cc):
    """Rank of a block restriction. The low nibble stores binary row zero."""
    pivots = [0] * (4 * len(cc))
    rank = 0
    for i in rr:
        blocks = [rows[i][j] for j in cc]
        for shift in range(0, 16, 4):
            value = 0
            for b in blocks:
                value = (value << 4) | ((b >> shift) & 15)
            while value:
                k = value.bit_length() - 1
                if not pivots[k]:
                    pivots[k] = value
                    rank += 1
                    break
                value ^= pivots[k]
    return rank


def test_minors(rows):
    """Return the first obstruction, or None after all nonempty square tests."""
    t, g = len(rows), len(rows[0])
    require(all(len(row) == g for row in rows), "shape")
    for k in range(1, min(t, g) + 1):
        tested = 0
        for rr in combinations(range(t), k):
            for cc in combinations(range(g), k):
                rank = binary_rank(rows, rr, cc)
                if rank < 4 * k:
                    return rr, cc, rank
                tested += 1
        require(tested == comb(t, k) * comb(g, k), "minor count")
    return None


def product(a, b):
    """Composition in the row-major block convention."""
    v = 0
    for i in range(4):
        for j in range(4):
            if a >> (4*i + j) & 1:
                v ^= ((b >> (4*j)) & 15) << (4*i)
    return v


@lru_cache(maxsize=None)
def field(slopes):
    span = {0}
    for b in slopes:
        span |= {a ^ b for a in span}
    require(len(span) == 16 and I in span, "slope span")
    inv = {}
    for a in span:
        for b in span:
            p = product(a, b)
            require(p in span and p == product(b, a), "multiplication field")
            if p == I:
                inv[a] = b
    require(set(inv) == span - {0}, "unit group")
    return inv


def grs(rows):
    require(all(v == I for v in rows[0]) and all(r[0] == I for r in rows),
            "normalization")
    inv = field(rows[1])
    require(all(v in inv for row in rows for v in row), "mixed fields")
    x = [inv[v] ^ I for v in rows[1]]
    require(x[1] != 0, "rank below two")
    for row in rows[2:]:
        slope = inv[row[1]] ^ I
        if any(product(x[1], inv[v] ^ I) != product(slope, w)
               for v, w in zip(row, x, strict=True)):
            return False
    return True


def mul(a, b):
    p = 0
    for _ in range(4):
        if b & 1:
            p ^= a
        b >>= 1
        a <<= 1
        if a & 16:
            a ^= 19
    return p


def block(a):
    return sum(((mul(a, 1 << j) >> i) & 1) << (4*i+j)
               for i in range(4) for j in range(4))


def sharpness():
    rows = tuple(tuple(block(int(v, 16)) for v in word)
                 for word in ("11111111", "12345678", "134fae8b", "15a762ec"))
    require(test_minors(rows) is None and not grs(rows), "length twelve")
    inv = field(rows[1])
    det = 0
    for cols in permutations((0, 1, 3)):
        term = I
        for i, j in enumerate(cols):
            term = product(term, inv[rows[i][j]])
        det ^= term
    require(det == block(12), "reciprocal minor")
    # This perturbation of a four-column restriction preserves every proper minor.
    trap = tuple(tuple(block(int(v, 16)) for v in word)
                 for word in ("1111", "1234", "134f", "14b2"))
    require(test_minors(trap) == (tuple(range(4)), tuple(range(4)), 12),
            "highest minor control")


def enumerate_c7(data, out):
    reps = {i: (I, *x) for n, i, *x in records(data/"reps.txt") if n == 9}
    lists, graphs = defaultdict(list), defaultdict(set)
    for g, i, *x in records(data/"rows.txt"):
        if g == 7:
            require(len(x) == 6 and i in reps, "vertex")
            lists[i].append((I, *x))
    for i, a, b in records(data/"edges.txt"):
        require(0 <= a < b < len(lists[i]) and (a, b) not in graphs[i], "edge")
        graphs[i].add((a, b))
    require(len(reps) == 5663 and sum(map(len, lists.values())) == 48648
            and sum(map(len, graphs.values())) == 1190, "Q7 input")
    writer = csv.writer(out, lineterminator="\n")
    writer.writerow("frame,a,b,c,d,failed_rows,failed_columns,binary_rank,reciprocal_rank".split(","))
    passed, failed = Counter(), Counter()
    for i, edges in sorted(graphs.items()):
        for vertices in four_cliques(edges):
            rows = ((I,)*7, reps[i], *(lists[i][v] for v in vertices))
            obstruction = test_minors(rows)
            if obstruction is None:
                require(grs(rows), f"non-GRS lift {i} {vertices}")
                passed[i] += 1
                result = ("", "", "", 2)
            else:
                rr, cc, rank = obstruction
                require(len(rr) == 3 and min(rr) >= 2, "unexpected obstruction")
                failed[i] += 1
                result = (" ".join(map(str, rr)), " ".join(map(str, cc)), rank, "")
            writer.writerow((i, *vertices, *result))
    require(passed == {i: 70 for i in range(5651, 5657)}
            and failed == {5655: 56}, "C7 distribution")
    print(f"C7: {sum(passed.values())} GRS, {sum(failed.values())} singular. "
          "Length 12 witness and highest minor control verified.", file=sys.stderr)


if __name__ == "__main__":
    sharpness()
    enumerate_c7(DATA, sys.stdout)
