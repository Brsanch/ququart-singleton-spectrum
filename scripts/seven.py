"""g=4. Exhaust orthogonal extensions in the eight-dimensional graph complement."""
from functools import lru_cache
from itertools import combinations
from pathlib import Path
import sys

I=0x8421
def span(basis):
    values=[0]
    for x in basis:
        values += [x^y for y in values]
    return values

def row(a,i):
    return (a>>(4*i))&15

@lru_cache(maxsize=65536)
def images(a):
    return span(row(a,i) for i in range(4))

def mul(a,b):
    p=images(b)
    return sum(p[row(a,i)]<<(4*i) for i in range(4))

def tr(a):
    return sum(((a>>i)&1)<<(4*(i%4)+i//4) for i in range(16))

def unit(a):
    return len(set(images(a)))==16

def inverse(a):
    p=images(a)
    return sum(p.index(1<<i)<<(4*i) for i in range(4))

forms=sorted(k for k in span((1<<(4*i+j))^(1<<(4*j+i))
                             for i,j in combinations(range(4),2)) if unit(k))
assert len(forms)==28

def assignments(M):
    # Three independent choices. The fourth term is forced by sum K_i M_i^T=0.
    terms=[{mul(k,tr(m)):k for k in forms} for m in M]
    diag=[{x:mul(m,x) for x in terms[i]} for i,m in enumerate(M)]
    for x,a in terms[0].items():
        for y,b in terms[1].items():
            for z,c in terms[2].items():
                w=x^y^z
                d=terms[3].get(w)
                if d and unit(a^b^c^d) and unit(diag[0][x]^diag[1][y]^diag[2][z]^diag[3][w]):
                    yield (a,b,c,d)

def nullspace(eqs):
    # Eliminate columns and track a spanning basis of all dependencies.
    base={}
    out=[]
    for j in range(16):
        v=sum(((a>>j)&1)<<i for i,a in enumerate(eqs))
        w=1<<j
        while v and v.bit_length() in base:
            x,y=base[v.bit_length()]
            v^=x
            w^=y
        if not v:
            out.append(w)
        else:
            base[v.bit_length()]=(v,w)
    assert len(out)==8
    return span(out)

def restrictions(M):
    # Low four nibbles are graphs. The high two are the two old axes.
    basis=[sum(row(x,i)<<(4*j) for j,x in enumerate(R)) for R in ((I,)*4,M) for i in range(4)]
    words=[v|(i<<16) for i,v in enumerate(span(basis))]
    sets=[]
    for triple in combinations(range(6),3):
        mask=sum(15<<(4*i) for i in triple)
        restriction={w&mask for w in words}
        assert len(restriction)==256
        sets.append((mask,restriction))
    return basis,sets

def extend(basis,sets,K):
    def dual(w):
        return sum(images(k)[row(w,j)]<<(4*j) for j,k in enumerate(K))
    eqs=[dual(b) for b in basis]
    U=nullspace(eqs)
    assert all((x&b).bit_count()%2==0 for x in U for b in eqs)
    good={x for x in U if all(x&mask not in old for mask,old in sets)}
    assert all(x&15 for x in good)
    choices=[sorted(x for x in good if x&15==1<<i) for i in range(4)]
    ranks=[0,0,0]
    def visit(B,W):
        if len(B)==4:
            # The index of each vector in W is its vector of coefficients.
            assert len(set(W))==16 and all(x in good for x in W[1:])
            gram=[sum(((dual(x)&y).bit_count()%2)<<i for i,y in enumerate(B)) for x in B]
            r=len(set(span(gram))).bit_length()-1
            assert r in (0,2,4)
            ranks[r//2]+=1
            return
        for x in choices[len(B)]:
            if all(x^y in good for y in W):
                visit(B+[x],W+[x^y for y in W])
    visit([],[0])
    return len(good),*ranks

def main():
    src=Path(__file__).resolve().parents[1]/'quantum'/'reps.txt'
    print('id,K0,K1,K2,K3,escaping_vectors,rank0,rank2,rank4')
    count=0
    with src.open() as stream:
        for line in stream:
            n,i,*m=map(int,line.split())
            if n!=6:
                continue
            M=(I,*m)
            assert i==count and len(M)==4
            count+=1
            old=restrictions(M)
            for K in sorted(assignments(M)):
                values=extend(*old,K)
                print(i,*K,*values,sep=',')
                if values[-1]:
                    raise SystemExit('full rank third axis form found on graph extension')
    assert count==341
if __name__=='__main__':
    if not __debug__:
        sys.exit('Keep assertions enabled')
    main()
