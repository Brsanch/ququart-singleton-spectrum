"""Reconcile independently generated endpoint and obstruction bounds.
Run after the finite checkers. The reduction to these tests is in §§2–7.
"""
from collections import Counter, defaultdict
from csv import DictReader
from itertools import product
from math import comb
from pathlib import Path
import sys

root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root))
from check import M, binary_checks, witnesses

if not __debug__:
    raise SystemExit('Assertions required')

def records(name):
    with (root/name).open() as stream:
        yield from DictReader(stream)

def shorten(matrix):
    # Clear the first site by an ordinary scalar pivot, then omit it.
    v=next(r for r in matrix if r[0])
    scale=next(c for c in range(1,16) if M[c][v[0]]==1)
    basis=[[x^M[M[u[0]][scale]][y] for x,y in zip(u[1:],v[1:])]
           for u in matrix if u is not v]
    assert len(basis)==len(matrix)-1
    return basis

def lower():
    result=set()
    restrictions=0
    for g,m,kind,weights in witnesses():
        while len(m)>=2:
            t=len(m)
            assert len(weights)==g+t and 2<=t<=g
            binary_checks(m,weights,kind=='H')
            restrictions+=comb(g+t,t)
            result.add((g,t))
            m=shorten(m)
            weights=weights[1:]
    assert restrictions==28865
    print('Binary restrictions on all d>=3 witnesses',restrictions,file=sys.stderr)
    return result

def grs_cases():
    # Enumerate all homogeneous cubics (t=5), all constants
    # (t=6), and all dehomogenized sextics with three prescribed zeros (t=4).
    field=range(16)
    cubes={M[a][M[a][a]] for a in field}
    assert len(cubes)==6
    cubic=Counter()
    sextic=0
    factors=[M[x][x^1] for x in field]
    for a,b,c,d in product(field,repeat=4):
        y=[a^M[x][b^M[x][c^M[x][d]]] for x in field]
        values=y+[d]
        if any(values) and all(v==0 or v not in cubes for v in values):
            cubic[sum(v!=0 for v in values)]+=1
        if all(M[factors[x]][y[x]] not in cubes for x in range(2,16)):
            sextic+=1
    assert sextic==0 and set(cubic)=={16}
    print('GRS admissible cubic supports',dict(cubic),'normalized sextic solutions',sextic,file=sys.stderr)
    constants=set()
    for a in field:
        values=[a]*17
        if a and all(v not in cubes for v in values):
            constants.add(len(values))
    assert constants and cubic[16] == 170
    return {5:set(cubic),6:constants}

def graph_bounds():
    summary=defaultdict(Counter)
    for r in records('classical/data/counts.csv'):
        g=int(r['g'])
        s=summary[g]
        s['frames']+=1
        s['nonempty']+=int(r['rows'])>0
        for k in ('rows','edges','triangles'):
            s[k]+=int(r[k])
    # Exact budgets forced by the subline orbit argument of §3.
    assert summary[9]['edges']==4*comb(6,2)
    assert summary[8]['triangles']==5*comb(7,3)
    # By the orbit and common-field arguments in Sections 3 and 4.
    assert set(summary)==set(range(8,14))
    caps={g:17-g for g in summary}
    assert sum(s['frames'] for s in summary.values())==3267
    assert sum(s['rows'] for s in summary.values())==35524
    assert sum(s['edges'] for s in summary.values())==281
    assert sum(s['triangles'] for s in summary.values())==294
    return caps

def obstruction_bounds():
    small=list(records('seven.csv'))
    assert len(small)==1311 and all(int(r['rank4'])==0 for r in small)
    assert sum(int(r['rank0']) for r in small)==861
    assert all(int(r['rank2'])==0 for r in small)
    assert len({r['id'] for r in small})==245
    q6=[list(map(int,line.split())) for line in (root/'quantum/assignments.txt').read_text().splitlines()]
    assert len(q6)==3413 and max(x[3] for x in q6)<15
    q7=[list(map(int,line.split())) for line in (root/'quantum/triangles.txt').read_text().splitlines()]
    assert len(q7)==580 and all(x[4]==0 for x in q7)
    cap=graph_bounds()
    supports=grs_cases()
    # Apply the proved small-case exclusions with shortening. For g>=16
    # a shortening to two rows would give more than 255 nonzero points.
    small_cap={4:2,6:3,7:4}
    possible=set()
    for g in range(1,17):
        for t in range(2,g+1):
            if g>=16:
                assert 15*(g+2)>255
                continue
            if t>small_cap.get(g,g):
                continue
            if (g==8 and t>=5) or (g>=9 and t>=4):
                # For g>=14 the global ceiling follows from Theorem A.
                if t>cap.get(g,17-g):
                    continue
                if t>=5 and g+t not in supports.get(t,set()):
                    continue
                if t==4 and g+t==14:
                    continue
            possible.add((g,t))
    return possible

def main():
    possible=obstruction_bounds()
    attained=lower()
    assert possible==attained,(possible-attained,attained-possible)
    paper=(root/'paper.tex').read_text(encoding='utf-8')
    line, = [s for s in paper.splitlines() if s.startswith('T(g)&')]
    thresholds=list(map(int,line.split('&')[1:]))
    assert thresholds==[max([1]+[t for g,t in possible if g==j]) for j in range(1,17)]
    params=sorted((g+t,g-t,t+1,g,t) for g,t in possible)
    assert len({r[:2] for r in params})==len(params)==36
    assert [n for n,k,*_ in params if k==0]==[4,6,10]
    print('n,k,d,g,t')
    for r in params:
        print(*r,sep=',')

if __name__=='__main__':
    main()
