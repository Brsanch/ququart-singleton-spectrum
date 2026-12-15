"""Derive one table per g, including representatives with no lifts."""
from collections import Counter
def records(name):
    with open(name+'.txt', encoding='ascii') as stream:
        for line in stream:
            yield tuple(map(int, line.split()))

reps = {(n-2,i): m for n,i,*m in records('reps') if n>=8}
rows = {(g,i): seq[-1] for g,i,*seq in records('prefix')}
assert rows.keys() == reps.keys()
dim = Counter()
hist = Counter()
counts = Counter()
kernels = Counter()
assign = Counter()
dist = Counter()
for i,j,d,h in records('q6'):
    assert counts[i]==j
    counts[i]+=1
    kernels[i]+=2**d
    assign[i]+=h
    dim[d]+=1
for i,j,u,b,*x in records('assignments'):
    assert b==len(x) and b<15
    hist[b]+=1
    dist[i,b]+=1
with open('by_rep.csv','w',encoding='ascii') as out:
    out.write('g,id,third_rows,kernel_vectors,valid_forms,escape0,escape1,escape2,escape3,pairs,edges,triangles\n')
    for (g,i),n in rows.items():
        if g==6:
            assert counts[i]==n and assign[i]==sum(dist[i,b] for b in range(4))
            print(g,i,n,kernels[i],assign[i],*(dist[i,b] for b in range(4)),'','','',sep=',',file=out)
    pairs=edges=tri=0
    for i,n,e,t in records('q7'):
        assert n==rows[7,i]
        b=n*(n-1)//2
        print(7,i,n,'','','','','','',b,e,t,sep=',',file=out)
        pairs+=b
        edges+=e
        tri+=t
print('Q6 nullities',sorted(dim.items()))
print('Q6 kernel vectors, valid assignments, participating stacks, representatives',
      sum(kernels.values()),sum(assign.values()),sum(h>0 for i,j,d,h in records('q6')),sum(v>0 for v in assign.values()))
print('Q6 escapes',sorted(hist.items()))
print('Q7 pairs, edges, triangles',pairs,edges,tri)
