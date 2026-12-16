"""Direct monomial checks for the balanced non-GRS automorphism generators."""
from pathlib import Path
import csv
from reduce import gf
from catalog import order

def compose(G,H):
    a,p,x=G
    b,q,y=H
    def f(z):
        for _ in range(a):z=gf(z,z)
        return z
    return ((a+b)%4,tuple(p[j] for j in q),tuple(gf(x[j],f(z)) for j,z in zip(q,y)))

def scalar(c):
    return (0,tuple(range(12)),(c,)*12)

def power(G,n):
    T=scalar(1)
    for _ in range(n):T=compose(G,T)
    return T

def check(code,e,pi,r):
    perm=tuple(int(i,16) for i in pi)
    s=tuple(int(i,16) for i in r)
    assert sorted(perm)==list(range(12)) and len(s)==12 and min(s)>0
    A=[list(map(lambda x:int(x,16),code[i:i+6])) for i in range(0,36,6)]
    for i,row in enumerate(A):
        y=[0]*12
        for j,x in enumerate([int(h==i) for h in range(6)]+row):
            for _ in range(e):x=gf(x,x)
            y[perm[j]]=gf(s[j],x)
        for j in range(6):
            z=0
            for h in range(6):z ^= gf(y[h],A[h][j])
            assert y[j+6]==z
    return (e,perm,s)

def verify():
    with Path(__file__).with_name('classical.csv').open() as f:
        S=[r['tail'] for r in csv.DictReader(f) if r['GRS']=='0' and r['dimension']=='6']
    assert len(S)==2
    h=check(S[0],0,'a9b834756021','d15a479e18ad')
    assert order(h[1])==6 and power(h,6)==scalar(2)
    assert all(power(scalar(2),i)!=scalar(1) for i in range(1,15))
    a=check(S[1],0,'741ba9852360','b4a65871a1b1')
    b=check(S[1],2,'ab0831547296','71c444933e14')
    assert order(a[1])==6 and order(b[1])==4
    assert power(a,6)==scalar(1) and power(a,3)==power(b,2)
    assert compose(compose(a,b),a)==b
    assert compose(b,scalar(2))==compose(scalar(3),b)
    assert len({compose(power(a,i),power(b,j))[1] for i in range(6) for j in range(2)})==12
    print('Balanced generator actions and group relations verified.')

if __name__=='__main__':
    if not __debug__:raise SystemExit('assertions required')
    verify()
