"""Second algebraic proof of the length-14 obstruction by Boolean reduction."""
# Use powers of a primitive root of x^4+x^3+1, distinct encoding from check.py.
def times_alpha(a):
    return ((a << 1) ^ (25 if a & 8 else 0))
exp = [1]
for _ in range(14):
    exp.append(times_alpha(exp[-1]))
assert set(exp) == set(range(1,16)) and times_alpha(exp[-1]) == 1

def indicator(a):
    return int(bool(a) and exp.index(a)%3 != 0)

def terms(x):
    # F(x)=x(x+1) times an arbitrary cubic. Variable (4*i+j) is
    # the coefficient of alpha^j in the coefficient of X^i.
    a, b = exp.index(x), exp.index(x^1)
    c = [exp[(a*(i+1)+b+j)%15] for i in range(4) for j in range(4)]
    yield from (1<<i for i,v in enumerate(c) if indicator(v))
    for i,u in enumerate(c):
        for j in range(i):
            v=c[j]
            if indicator(u^v)^indicator(u)^indicator(v):
                yield (1<<i)|(1<<j)

def boolean_product():
    f={0}
    sizes=[]
    for x in range(2,16):
        new=set()
        for term in terms(x):
            for prior in f:
                mask = prior|term
                if mask in new:
                    new.remove(mask)
                else:
                    new.add(mask)
        f=new
        sizes.append(len(f))
    print(sizes)
    assert sizes == [79, 1303, 7471, 19633, 29397, 32531, 32731, 32779,
                     27894, 24912, 23820, 23014, 16346, 0]

if __name__=='__main__':
    if not __debug__:
        raise SystemExit('no -O')
    boolean_product()
