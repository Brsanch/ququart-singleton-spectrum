"""Regenerate the new classifications after verification of the input graphs."""
import csv
from collections import Counter
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import catalog

HERE=Path(__file__).resolve().parent
ROOT=HERE.parent

def require(condition,message):
    if not condition:raise ValueError(message)

def run(args,source=None,target=None,cwd=HERE):
    with open(source or os.devnull,'rb') as f:
        if target:
            with open(target,'wb') as out:
                subprocess.run(args,stdin=f,stdout=out,check=True,cwd=cwd)
        else:subprocess.run(args,stdin=f,check=True,cwd=cwd)


def compare(tmp,name,rows):
    with (tmp/name).open('w',newline='') as out:
        csv.writer(out,lineterminator='\n').writerows(rows)
    require((HERE/name).read_bytes()==(tmp/name).read_bytes(),name)

def reject(args,data):
    p=subprocess.run(args,input=data,stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL)
    require(p.returncode==2,'expected malformed input to be rejected')

def main(tmp):
    py=[sys.executable,'-B']
    cc=[os.environ.get('CXX','c++'),'-std=c++17','-O3','-UNDEBUG','-Wall','-Wextra','-pedantic','-I',ROOT/'quantum']
    from reduce import sample11, multiply, minors, records, gf
    from generators import verify
    run(py+['balanced/verify.py',ROOT,'--audit'])
    run(py+['reduce.py',ROOT,HERE/'balanced/cases.tsv'],target=tmp/'arrays.txt')
    run(cc+['orbits.cpp','-o',tmp/'orbits'])
    for t in (4,5,6):
        run([tmp/'orbits','12',str(t)],tmp/'arrays.txt',tmp/f'maps{t}')
    table=catalog.classical(tmp)
    compare(tmp,'classical.csv',table)
    for row in table[1:]:
        projective, binary, sites = row[7], row[8], row[10]
        require(binary == 15*projective and sum(map(int, sites.split())) == 12,
                "group kernel or site partition")
    require(Counter(r[0] for r in table[1:]) == {4:4,5:4,6:5,7:4,8:4}, "orbit counts")
    verify()
    matches(table,gf)
    key,A=sample11(ROOT)
    assert key==(5504,0,1) and minors(A)
    u,v=A[1][1:3]
    assert (u,v,multiply(u,v),multiply(v,u))==(4699,9150,60375,24310)
    bad=[list(r) for r in A]
    bad[-1]=bad[-2][:]
    assert not minors(bad)
    row=(tmp/'arrays.txt').read_text().splitlines()[0].split()
    row[2]='0'+row[2][1:]
    reject([tmp/'orbits','12','4'],(' '.join(row)+'\n').encode())
    print('Class counts by dimension and GRS flag',Counter((r[0],r[3]) for r in table[1:]))

def matches(table,gf):
    # Keri A-lists for (4,8), (5,7), (6,6), restored borders.
    # t, A-list number, exponent, permutation, scale, target tail.
    def gen(t,r):
        g=12-t
        assert len(r)==t*g
        return [[int(i==j) for j in range(t)]+[int(x,16) for x in r[i*g:(i+1)*g]] for i in range(t)]
    for t,num,e,pi,s,tail in [
       (4,1,0,'489503a1267b','16ab63c86a27','1111111112345678134fae8b15a762ec'),
       (5,1,1,'1b738204956a','9c27e5737185','111111112345671349de814926b515d6782'),
       (6,1,1,'35271b04a968','6b8c9e288218','1111111234561349d214eb8515f678167def'),
       (6,2,0,'170259a6348b','9acbc3515fc3','111111123456134fae14f27515a76216e527')]:
        A=gen(t,[r[4] for r in table[1:] if r[0]==t and r[3]=='0'][num-1])
        B=gen(t,tail)
        p=[int(h,16) for h in pi]
        scale=[int(h,16) for h in s]
        assert sorted(p)==list(range(12)) and len(s)==12 and min(scale)>0
        for i in range(t):
            for j in range(12):
                z=gf(scale[j],B[i][p[j]])
                for k in range(t):
                    v=A[k][j]
                    for _ in range(e): v=gf(v,v)
                    z^=gf(gf(scale[k],B[i][p[k]]),v)
                assert z==0
    print('All four semilinear maps to complete arc representatives verified.')

if __name__=='__main__':
    if len(sys.argv)!=1 or not __debug__:raise SystemExit('Run verify.py with assertions enabled')
    with TemporaryDirectory() as work:main(Path(work).resolve())
