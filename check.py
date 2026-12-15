"""Finite arithmetic checks. No spread or lift search. Python 3.10+."""
from functools import reduce
from math import comb
from itertools import combinations
from operator import xor

K = range(16)


def mul(a, b):
    """Carryless product, then reduction modulo X^4 + X + 1."""
    assert a in K and b in K
    p = 0
    while b:
        if b & 1:
            p ^= a
        a <<= 1
        b >>= 1
    for i in (6, 5, 4):
        if (p >> i) & 1:
            p ^= 19 << (i - 4)
    return p


M = [[mul(a, b) for b in K] for a in K]


def power(a, d):
    assert d >= 0
    v = 1
    while d:
        if d & 1:
            v = M[v][a]
        a = M[a][a]
        d >>= 1
    return v


def prod(a):
    return reduce(lambda x, y: M[x][y], a, 1)


def trace(x):
    return reduce(xor, (power(x, e) for e in (1, 2, 4, 8)))


def rank(rows):
    a = [list(row) for row in rows]
    r = 0
    for j in range(len(a[0])):
        for i in range(r, len(a)):
            if a[i][j]:
                a[r], a[i] = a[i], a[r]
                s = M[power(a[r][j], 14)]
                a[r] = [s[v] for v in a[r]]
                for u in a[r+1:]:
                    if u[j]:
                        s = M[u[j]]
                        for h, val in enumerate(a[r]):
                            u[h] ^= s[val]
                r += 1
                break
    return r


def alt(a, b, u, v):
    return trace(M[a][M[u][M[v][v]] ^ M[v][M[u][u]]] ^ M[b][M[u][power(v, 4)]])


def local_checks():
    cubes = {power(x, 3) for x in K}
    assert len(cubes) == 6 and {power(2, i) for i in range(15)} == set(K) - {0}
    masks = set()
    for a in K:
        for b in (0, 1, 6, 7):
            assert all(alt(a, b, u, u) == 0 for u in K)
            mask = tuple(alt(a, b, x, y) for x, y in combinations((1, 2, 4, 8), 2))
            masks.add(mask)
            nonsingular = all(any(alt(a, b, u, v) for v in K) for u in range(1, 16))
            assert nonsingular == ((a not in cubes) != (b != 0))
    assert len(masks) == 64


def evaluate(t, xs, extra=()):
    cols = [[power(x, i) for i in range(t)] for x in xs]
    return list(zip(*(cols + list(extra))))


def systematic(block):
    return [[int(i == j) for j in range(len(block))] + r for i, r in enumerate(block)]


def witnesses():
    inf = lambda t: [0] * (t-1) + [1]
    nucleus = [0, 1, 0]
    yield 1, [[1, 1]], 'H', [1]*2
    yield 2, evaluate(2, [0, 1, 6, 7]), 'H', [1]*4
    yield 3, evaluate(3, [0, 1, 6, 7], [inf(3), nucleus]), 'S', [2]*6
    yield 4, evaluate(2, [0] + [power(2, i) for i in range(0, 15, 3)]), 'S', [2]*6
    yield 5, systematic([[1]*5, [1,3,7,10,15], [1,6,5,8,10],
                         [1,9,13,6,3], [1,13,14,5,7]]), 'H', [1]*10
    yield 6, [[2,0,0,1,1,4,2,2,1], [0,1,0,1,6,14,1,6,13],
              [0,0,2,1,13,15,12,7,4]], 'H', [1]*9
    yield 7, systematic([[1]*7, [1,2,8,15,3,14,9], [1,8,15,2,14,9,3],
                         [1,15,2,8,9,3,14]]), 'H', [1]*11
    w = [11 ^ x ^ M[6][power(x,2)] ^ M[7][power(x,4)] for x in K]
    assert w == [11]*4 + [13]*4 + [6]*4 + [0]*4
    yield 8, evaluate(4, range(12)), 'S', w[:12]
    a = [reduce(xor, (M[c][power(x,i)] for i,c in enumerate((13,14,14,5,8,11))))
         for x in K]
    assert a[13:] == [0,0,0]
    yield 9, evaluate(4, range(13)), 'S', a[:13]
    yield 10, evaluate(3, range(13)), 'S', a[:13]
    yield 11, evaluate(6, K, [inf(6)]), 'S', [2]*17
    yield 12, evaluate(4, K), 'S', [2]*16
    yield 13, evaluate(4, K, [inf(4)]), 'H', [1]*17
    yield 14, evaluate(3, K, [inf(3)]), 'S', [
        2 if x == 16 else M[2][power(power(x,3)^x^1, 3)] for x in range(17)]
    yield 15, evaluate(3, K, [inf(3), nucleus]), 'S', [
        M[2][power(power(x,4)^x^2, 3)] for x in K] + [2,2]


def binary_checks(rows, weights, hermitian):
    """Recheck the actual binary Gram pairings and all coordinate restrictions."""
    basis = [[M[s][x] for x in r] for r in rows for s in (1,2,4,8)]
    forms = [(0,w) if hermitian else (w,0) for w in weights]
    for u,v in combinations(basis, 2):
        assert not reduce(xor, (alt(a,b,x,y) for (a,b),x,y in zip(forms,u,v)))
    blocks = [[sum(((x >> j) & 1) << i for i,x in enumerate(col))
               for j in range(4)] for col in zip(*basis)]
    for sub in combinations(blocks, len(rows)):
        pivots = {}
        for block in sub:
            for word in block:
                while word:
                    i = word.bit_length()
                    if i not in pivots:
                        pivots[i] = word
                        break
                    word ^= pivots[i]
                assert word
        assert len(pivots) == len(basis)


def check_endpoints():
    top = [1,2,3,2,5,3,4,4,4,3,6,4,4,3,3]
    seen = []
    for g, r, mode, weights in witnesses():
        t = len(r)
        n = t + g
        seen.append(g)
        assert t == top[g-1] and t <= g
        assert len(weights) == n and all(len(row) == n for row in r)
        assert mode in ('H','S')
        h = mode == 'H'
        binary_checks(r,weights,h)
        assert all((w != 0 and power(w, 4) == w) if h else power(w,5)^power(w,10) == 1
                   for w in weights)
        for u in r:
            for v in r:
                assert reduce(xor, (prod([w,x,power(y,4 if h else 2)])
                                    for w,x,y in zip(weights,u,v))) == 0, (g,u,v)
        count = 0
        cols = list(zip(*r))
        for sub in combinations(cols, t):
            assert rank(sub) == t, (g,sub)
            count += 1
        print(f"g={g:2}  [[{n},{g-t},{t+1}]]  {mode}  {count} full minors")
    assert seen == list(range(1,16)) and sum(t-1 for t in top) == 36
    states = [(2*g, t+1) for g,t in enumerate(top,1) if g == t]
    assert [n for n,d in states] == [2,4,6,10]
    assert [n for n,d in states if d >= 3] == [4,6,10]


# R = K[z0,...,z3]/(z_i^10+z_i^5+1). Sparse coefficient dictionaries.
def times_linear_power(f, lin, e):
    """Multiply by (sum lin[i]*z_i)^e for e = 1,2,4,8 in R."""
    out = {}
    for i, c in enumerate(lin):
        scale = M[power(c, e)]
        for key, a in f.items():
            d = key[i] + e
            # z^15 = 1; z^10 = z^5 + 1.
            if d >= 15:
                d -= 15
            for b in ([d] if d < 10 else [d-5, d-10]):
                k = key[:i] + (b,) + key[i+1:]
                out[k] = out.get(k, 0) ^ scale[a]
    return {k:a for k,a in out.items() if a}


def sextic():
    # Interpolate F of degree <= 5 with F(0)=F(1)=0 at x=0,...,5.
    def lagrange(x, j):
        den = prod(j ^ y for y in range(6) if y != j)
        num = prod(x ^ y for y in range(6) if y != j)
        return M[num][power(den, 14)]

    one = {(0,0,0,0):1}
    f = one
    sizes = []
    for x in range(6,16):
        lin = [lagrange(x,j) for j in range(2,6)]
        assert all(lin)
        a = times_linear_power(times_linear_power(f, lin, 1), lin, 4)
        b = times_linear_power(times_linear_power(f, lin, 2), lin, 8)
        f = {k:a.get(k,0)^b.get(k,0) for k in a.keys() | b.keys() if a.get(k,0) != b.get(k,0)}
        sizes.append(len(f))
    print("Sextic identity, nonzero coefficients", sizes)
    assert sizes == [28,280,1129,1740,1892,1877,1879,1852,1863,0]


def arithmetic():
    order = 4*16*15*17
    assert order == 16320 and comb(17,3) == 68*comb(5,3)
    for m, lower_bound in [(6,4),(7,5)]:
        on = 68 * comb(12,m-5)
        off = comb(17,m)-on
        assert 2*order//3 < off < order and order % (off-order//2)
        assert 3 + (1 if order % on == 0 else 2) == lower_bound
    assert (4*comb(6,2),5*comb(7,3)) == (60,175)
    for n, expected in ((11,-162),(12,-324)):
        assert sum((-1)**j*comb(n,j)*4**(6-min(j,12-j)) for j in range(n+1)) == expected


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    arithmetic()
    local_checks()
    check_endpoints()
    sextic()
