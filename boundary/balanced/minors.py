"""Independent column dependence search and direct right-kernel checks."""
from functools import lru_cache
from itertools import combinations


@lru_cache(None)
def columns(b):
    # Four binary columns of one 4 by 4 block. Each is a four-bit integer.
    return tuple(sum((b >> (4*i+j) & 1) << i for i in range(4)) for j in range(4))


@lru_cache(None)
def subsets(n, k):
    return tuple(combinations(range(n), k))


def certificate(array):
    """Test every square block minor until a column dependency occurs."""
    t, g = len(array), len(array[0])
    tested = 0
    for k in range(1, min(t, g)+1):
        width = 4*k
        cut = (1 << width) - 1
        for rr in subsets(t, k):
            # Low width bits are projected columns. Upper bits record
            # the column combination giving them, initially a unit vector.
            tags = [1 << (width + i) for i in range(width)]
            projected = []
            for c in range(g):
                bits = [0, 0, 0, 0]
                for r in reversed(rr):
                    a, b, d, e = columns(array[r][c])
                    bits[0] = bits[0] << 4 | a
                    bits[1] = bits[1] << 4 | b
                    bits[2] = bits[2] << 4 | d
                    bits[3] = bits[3] << 4 | e
                projected.append(bits)
            for cc in subsets(g, k):
                tested += 1
                basis = [0]*width
                relation = 0
                rank = 0
                p = 0
                for c in cc:
                    for v in projected[c]:
                        x = v | tags[p]
                        p += 1
                        while x & cut:
                            index = (x & -x).bit_length() - 1
                            if not basis[index]:
                                basis[index] = x
                                rank += 1
                                break
                            x ^= basis[index]
                        else:
                            if not relation:
                                relation = x >> width
                if rank < width:
                    return tested, {
                        "rows": list(rr), "cols": list(cc), "rank": rank,
                        "right": [(relation >> (4*j)) & 15 for j in range(k)],
                        "blocks": [[array[i][j] for j in cc] for i in rr],
                    }
    return tested, None


def verify(array, witness):
    """Re-read original entries, multiply bit by bit and find rank via row operations."""
    rr, cc, vec = (witness[field] for field in ("rows", "cols", "right"))
    k = len(rr)
    t, g = len(array), len(array[0])
    if not (3 <= k == len(cc) == len(vec) <= min(t, g)
            and len(set(rr)) == len(set(cc)) == k
            and all(type(i) is int and 0 <= i < t for i in rr)
            and all(type(j) is int and 0 <= j < g for j in cc)
            and sum(i >= 2 for i in rr) >= 3):
        raise ValueError("illegal block indices")
    if not all(type(v) is int and 0 <= v < 16 for v in vec) or not any(vec):
        raise ValueError("invalid right vector")
    if witness["blocks"] != [[array[i][j] for j in cc] for i in rr]:
        raise ValueError("wrong original blocks")
    width = 4*k
    matrix = []
    for r in rr:
        for i in range(4):
            row = []
            dot = 0
            for j, x in zip(cc, vec):
                for b in range(4):
                    a = (array[r][j] >> (4*i+b)) % 2
                    dot += a * ((x >> b) % 2)
                    row.append(a)
            if dot % 2:
                raise ValueError("nonzero residual")
            matrix.append(row)
    # Use ordinary binary arrays. Sweep rows, eliminating pivot entries below.
    p = 0
    for j in range(width):
        u = next((i for i in range(p, width) if matrix[i][j]), None)
        if u is None:
            continue
        matrix[u], matrix[p] = matrix[p], matrix[u]
        for i in range(p+1, width):
            if matrix[i][j]:
                matrix[i] = [(x+y) % 2 for x, y in zip(matrix[i], matrix[p])]
        p += 1
    if p != witness["rank"] or p >= width:
        raise ValueError("rank mismatch")
