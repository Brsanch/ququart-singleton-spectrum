"""Build reproducible class tables from freshly computed isomorphism records."""
from collections import Counter, defaultdict
import csv
from hashlib import sha256
from pathlib import Path
import sys

HERE=Path(__file__).resolve().parent

def maps(path,m,arcs):
    aut=defaultdict(list)
    leaders={}
    for line in path.read_text().splitlines():
        a,b,*args=line.split()
        a,b=int(a),int(b)
        assert 0<=a<=b<m
        p=args[int(arcs)]
        assert sorted(int(x,16) for x in p)==list(range(len(p)))
        if a==b:
            aut[a].append(tuple(args))
        else:
            assert b not in leaders
        assert leaders.setdefault(b,a)==a
    assert set(leaders)==set(range(m))
    assert set(aut)==set(leaders.values())
    for group in aut.values(): assert len(set(group))==len(group)
    return aut,leaders

def compose(p,q):
    return tuple(p[x] for x in q)

def order(p):
    v=tuple(range(len(p)))
    for k in range(1,1000):
        v=compose(p,v)
        if v==tuple(range(len(p))):return k
    raise ValueError("unexpected element order")

def projective(aut):
    group={tuple(int(x,16) for x in p):int(e) for e,p,c in aut}
    assert len(group)==len(aut)
    for p,e in group.items():
        for q,f in group.items():
            assert group[compose(p,q)]==(e+f)%4
    cycles=Counter(order(p) for p in group)
    sites=sorted({tuple(sorted({p[i] for p in group})) for i in range(12)})
    spec=' '.join(f'{k}^{j}' for k,j in sorted(cycles.items()))
    site_lengths=' '.join(map(str,sorted(map(len,sites))))
    if len(group)==12:
        # Dic_3: a^6=1, b^2=a^3, b a b^{-1}=a^{-1}.
        a=next(p for p in group if order(p)==6)
        b=next(p for p in group if order(p)==4)
        assert compose(b,b)==compose(a,compose(a,a))
        assert compose(compose(a,b),a)==b
    return spec,site_lengths,len(set(group.values()))

def classical(d):
    out=[]
    for t in (4,5,6):
        entries=[line.split() for line in (d/'arrays.txt').read_text().splitlines() if int(line.split()[0])==t]
        aut,leaders=maps(d/f'maps{t}',len(entries),True)
        for a in sorted(aut):
            group=aut[a]
            spec,site_lengths,frob=projective(group)
            _,g,code,*key=entries[a]
            size=len(group)
            out.append([t,12-t,a,g,code,' '.join(key),sum(b==a for b in leaders.values()),size,15*size,frob,site_lengths,spec])
    assert sum(r[6] for r in out)==1977
    for row in list(out):
        t,g,a,kind,s,*rest=row
        if t<g:
            dual=''.join(s[i*g+j] for j in range(g) for i in range(t))
            out.append([g,t,'dual '+str(a),kind,dual,'','',*rest[2:]])
    return [['dimension','codimension','id','GRS','tail','frame_and_vertices','presentations','projective_order','binary_order','Galois_image','site_orbit_sizes','element_order_counts']]+sorted(out,key=lambda r:r[0])
