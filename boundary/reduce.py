"""Read v1.0.0 compatibility records. Internal binary blocks are row major."""
from collections import Counter, defaultdict
from functools import cache
from itertools import combinations
from pathlib import Path
import sys

I=0x8421

def records(file):
    with file.open() as f:
        for line in f:
            yield tuple(map(int,line.split()))

@cache
def transpose(m):
    return sum(((m >> (4*j+i))&1) << (4*i+j) for i in range(4) for j in range(4))

def multiply(a,b):
    result=0
    while a:
        bit=(a & -a).bit_length()-1
        result ^= ((b >> (4*(bit%4))) & 15) << (4*(bit//4))
        a &= a-1
    return result

@cache
def models():
    # All possible images of a primitive alpha with alpha^4=alpha+1.
    result={}
    roots=0
    for a in range(65536):
        a2=multiply(a,a)
        if multiply(a2,a2)!=a^I: continue
        roots+=1
        table=[0]
        for b in [I,a,a2,multiply(a2,a)]:
            table += [x^b for x in table]
        assert len(set(table))==16
        table=tuple(table)
        for x in table:
            z=multiply(x,x)
            if multiply(z,z)!=x:
                if x in result: assert set(result[x])==set(table)
                else: result[x]=table
    assert roots==1344 and len(result)==4032
    return result

def scalar(rows):
    catalog=models()
    table=next((catalog[c] for c in rows[1] if c in catalog),None)
    if table is None or any(c not in table for r in rows for c in r):
        return None
    return tuple(tuple(table.index(c) for c in r) for r in rows)

def gf(a,b):
    z=0
    for _ in range(4):
        if b&1: z ^= a
        b >>= 1
        a <<= 1
        if a & 16: a ^= 19
    return z

inv=[0]+[next(y for y in range(1,16) if gf(x,y)==1) for x in range(1,16)]

def grs(A):
    d=inv[A[1][1]]^1
    assert d and all(r[0]==1 for r in A) and set(A[0])=={1}
    return all(gf(d,inv[x]^1)==gf(inv[r[1]]^1,inv[A[1][j]]^1) for r in A[2:] for j,x in enumerate(r))

def minors(A,new_only=False):
    t,g=len(A),len(A[0])
    for k in range(1,min(t,g)+1):
        for rr in combinations(range(t),k):
            if new_only and sum(i>=2 for i in rr)<3: continue
            for cc in combinations(range(g),k):
                piv={}
                for i in rr:
                    for h in range(0,16,4):
                        x=sum(((A[i][j]>>h)&15)<<(4*l) for l,j in enumerate(cc))
                        while x and (b:=x.bit_length()) in piv: x^=piv[b]
                        if not x: return False
                        piv[x.bit_length()]=x
    return True

def q7(root):
    q=root/"quantum"
    m={i:(I,*a) for n,i,*a in records(q/"reps.txt") if n==9}
    v=defaultdict(list)
    for g,i,*r in records(q/"rows.txt"):
        if g==7: v[i].append((I,*r))
    assert len(m)==5663 and sum(map(len,v.values()))==48648
    return m,v

def lifted(root):
    c=root/"classical"/"data"
    m={i:tuple(map(transpose,a)) for n,i,*a in records(c/"frames.txt") if n==10}
    vertices={(i,k):tuple(map(transpose,a)) for g,i,k,*a in records(c/"rows.txt") if g==8}
    assert len(m)==1777 and len(vertices)==12682
    for g,i,a,b in records(c/"edges.txt"):
        if g==8:
            yield (i,a,b),((I,)*8,m[i],vertices[i,a],vertices[i,b])
    m,v=q7(root)
    for i,a,b,c,_ in records(root/"quantum/triangles.txt"):
        A=((I,)*7,m[i],v[i][a],v[i][b],v[i][c])
        yield (i,a,b,c),A if minors(A,True) else None

def sample11(root):
    m,v=q7(root)
    for i,a,b in records(root/"quantum/edges.txt"):
        A=((I,)*7,m[i],v[i][a],v[i][b])
        if scalar(A) is None:
            assert minors(A)
            return (i,a,b),A
    raise ValueError("length 11 witness absent")

def balanced(path):
    for i,a,b,c,d,*data in records(path):
        assert len(data)==36
        yield (i,a,b,c,d),tuple(tuple(data[j:j+6]) for j in range(0,36,6))

def encode(A):
    return ''.join(format(x,'x') for r in A for x in r)

if __name__=='__main__':
    if not __debug__: raise SystemExit('assertions required')
    root=Path(sys.argv[1])
    print('11 witness',sample11(root),file=sys.stderr)
    jobs=[lifted(root)]
    if len(sys.argv)>2: jobs.append(balanced(Path(sys.argv[2])))
    count=Counter()
    bad=0
    for job in jobs:
        for key,A in job:
            t=len(key)+1
            if A is None:
                count[t,"singular"]+=1
                continue
            M=scalar(A)
            if M is None:
                bad+=1
                if bad<4: print('nonlinear',key,A,file=sys.stderr)
                count[t,"nonlinear"]+=1
                continue
            isgrs=grs(M)
            count[t,'GRS' if isgrs else 'exception']+=1
            print(t,int(isgrs),encode(M),*key)
    print(sorted(count.items()),file=sys.stderr)
    assert not bad
