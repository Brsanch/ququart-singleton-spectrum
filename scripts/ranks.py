"""Print independent equation indices for each Q7 triangle, in scan order."""
from itertools import combinations
from pathlib import Path

root = Path(__file__).resolve().parents[1]/'quantum'
def records(name):
    with open(root/(name+'.txt'), encoding='ascii') as stream:
        for s in stream:
            yield [int(z) for z in s.split()]

I = 0x8421
frames = {i:[I]+v for n,i,*v in records('reps') if n==9}
rows = {i:[] for i in frames}
for g,i,*v in records('rows'):
    if g==7:
        rows[i].append([I]+v)

def alternating(x,y):
    # Six coefficients of x K y^T, with x,y four-bit rows.
    return sum(((((x>>a)&(y>>b)) ^ ((x>>b)&(y>>a)))&1)<<j
               for j,(a,b) in enumerate(combinations(range(4),2)))
table = [[alternating(x,y) for y in range(16)] for x in range(16)]

def equations(A):
    for X,Y in combinations(A,2):
        for r in range(4):
            for s in range(4):
                yield sum(table[(x>>(4*r))&15][(y>>(4*s))&15]<<(6*j)
                          for j,(x,y) in enumerate(zip(X,Y)))

for i,u,v,w,nullity in records('triangles'):
    A=[[I]*7,frames[i],rows[i][u],rows[i][v],rows[i][w]]
    pivots={}
    indices=[]
    for h,z in enumerate(equations(A)):
        while z and z.bit_length() in pivots:
            z^=pivots[z.bit_length()]
        if z:
            pivots[z.bit_length()]=z
            indices.append(h)
    if set(pivots)!=set(range(1,43)) or nullity:
        raise SystemExit(f"rank defect at {i},{u},{v},{w}")
    print(i,u,v,w,*indices)
