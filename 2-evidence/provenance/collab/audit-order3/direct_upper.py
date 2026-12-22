"""Direct nine-leg experiment. Usage is recorded in AUDIT-D8-D9.md."""
from pathlib import Path
from itertools import combinations, permutations
from fractions import Fraction
from functools import cache
import gzip
import json
import os
import random
import subprocess
import sys
import tempfile
import zipfile
import numpy as np

ROOT = Path(sys.argv[2])
PACKET = Path(sys.argv[3])
SEPARATION = Path(sys.argv[4])
AUDIT = Path(__file__).resolve().parent
DATA = AUDIT / 'upper-test'
SECOND = ROOT / 'work' / 'second-night'
FIX = ROOT / 'night-rank4'
UNIT = np.eye(4,dtype=int).tolist()

def unpack(z,name):
    buf=z.read(name)
    if name.endswith('.gz'): buf=gzip.decompress(buf)
    return json.loads(buf)

def word_list():
    # Each vector occurs twice as a derivative target and each field strength once.
    # Draw from the multisets of derivative labels, before imposing any upper-data read.
    rng=random.Random(1709950)
    words=[]
    while len(words)<24:
        w=list(range(9))+list(range(6))
        rng.shuffle(w)
        if any(w[i]==i for i in range(6)):continue
        if any(len({6+j,*w[6+3*j:9+3*j]})!=4 for j in range(3)):continue
        if w not in words:words.append(w)
    return words

def fixtures():
    with zipfile.ZipFile(SEPARATION) as z:
        src=unpack(z,'local-data.json.gz')
        labels=unpack(z,'cheap-parent-labels.json')
    obs=[]; rows=[]
    for row,(ns,hs,pol,w) in zip(src['parent'],labels,strict=True):
        obs.append([w,[h for h,n in zip(hs,ns) for _ in range(n)],[a for a,n in zip(pol,ns) for _ in range(n)]])
        rows.append(row)
    for no in (10,11,12,13,14,15,0,1,2):
        h=np.loadtxt(FIX/f'one-upper-momenta-{no}.txt',dtype=int).tolist()
        mat=np.load(FIX/f'one-upper-spectrum-{no}.npz')['a']
        for spin,row in enumerate(mat):
            selectors=np.unravel_index(spin,(3,)*6)
            a=[]
            for v,t in zip(h[:6],selectors):
                axis=next(j for j,c in enumerate(v) if c)
                a.append(UNIT[[j for j in range(4) if j!=axis][t]])
            obs.append([h[6],h[:6],a]);rows.append(row.tolist())
    return rows,obs

def flint():
    sys.path.insert(0,str(ROOT/'morning-libs'))
    import flint as lib
    return lib

def row_basis():
    from math import gcd
    lib=flint()
    rows,obs=fixtures()
    # Use an ordinary full matrix of scalar graph evaluations. No Ward equations,
    # section data, global contact columns or lifts are used in interpolation.
    p=1009
    selected=[]
    for start in range(0,len(rows),364):
        ids=selected+list(range(start,min(start+364,len(rows))))
        m=lib.nmod_mat([[x%p for x in rows[i]] for i in ids],p).transpose()
        m,rank=m.rref()
        piv=[];c=0
        for j in range(rank):
            while not m[j,c]:c+=1
            piv.append(ids[c]);c+=1
        selected=piv
        if len(selected)==787:break
    print('unrestricted parent rank',len(selected),'last selected index',max(selected),flush=True)
    assert len(selected)==787
    DATA.mkdir(exist_ok=True)
    (DATA/'parents.json').write_text(json.dumps([obs[i] for i in selected],separators=(',',':')))
    (DATA/'indices.json').write_text(json.dumps(selected))
    (DATA/'words.txt').write_text('\n'.join(' '.join(map(str,w)) for w in word_list())+'\n')
    base=[rows[i] for i in selected]
    # Validate every archived scalar-graph row we will use by its literal 6! polynomial.
    graphs=np.loadtxt(PACKET/'d9-local-graphs.txt',dtype=int)
    for j,(i,v) in enumerate(zip(selected,base)):
        computed=raw_parent(obs[i],graphs)
        assert v==computed,(j,i,next(k for k,t in enumerate(v) if t!=computed[k]))
    print('all 787 x 787 raw interpolation entries independently verified',flush=True)

@cache
def det4(a,b,c,d):
    return sum(((-1)**sum(p[i]>p[j] for i,j in combinations(range(4),2)))*a[p[0]]*b[p[1]]*c[p[2]]*d[p[3]] for p in permutations(range(4)))

def raw_parent(fx,graphs):
    w,h,a=fx
    h=list(map(tuple,h))+[tuple(w)];a=list(map(tuple,a))
    t=np.array([[[det4(h[i],a[i],x,y) for y in h] for x in h] for i in range(6)],dtype=np.int64)
    perms=np.array([p+(6,) for p in permutations(range(6))])
    maximum=int(abs(t).max())
    dtype=np.int64 if 720*maximum**6<2**63 else object
    z=np.ones((len(graphs),720),dtype=dtype)
    for i in range(6):
        z*=t[perms[:,i],perms[:,graphs[:,2*i]].T,perms[:,graphs[:,2*i+1]].T]
    return z.sum(axis=1).tolist()

def evaluations():
    from concurrent.futures import ThreadPoolExecutor
    from threading import get_ident
    sys.path[:0]=[str(SECOND),str(ROOT)]
    from center_upper import frame
    parents=json.loads((DATA/'parents.json').read_text())
    # Write only the final trace table to the audit directory. The two filenames
    # per live evaluation are temporary and scoped to this audit.
    def evaluate(item):
        i,(w,h,a)=item
        wave=DATA/f'working-{get_ident()}.bin'
        ans=DATA/f'working-{get_ident()}.txt'
        wave.write_bytes(frame(w,h,a,-1))
        result=subprocess.run([SECOND/'DualDotUpper.exe',wave,DATA/'words.txt',ans],capture_output=True)
        if result.returncode:
            if b'OverflowException' not in result.stderr:raise RuntimeError(result.stderr)
            subprocess.run([SECOND/'BigUpper.exe',wave,DATA/'words.txt',ans],check=True)
        return list(map(int,ans.read_text().split()))
    records=[]
    with ThreadPoolExecutor(max_workers=3) as pool:
        for i,arr in enumerate(pool.map(evaluate,enumerate(parents))):
            assert len(arr)==24
            records.append(arr)
            if i%100==0:print('evaluated parent',i,flush=True)
    (DATA/'raw-traces.json').write_text(json.dumps(records,separators=(',',':')))

def test():
    lib=flint()
    Z=lib.fmpz_mat;Q=lib.fmpq_mat
    rows,_=fixtures()
    selected=json.loads((DATA/'indices.json').read_text())
    R=Z([rows[i] for i in selected])
    H=Z(json.loads((DATA/'raw-traces.json').read_text()))
    coords=Q(R).solve(Q(H),algorithm='dixon')
    num,den=coords.numer_denom()
    assert R*num==den*H
    with gzip.open(PACKET/'d9-fixed-inputs.json.gz','rt') as f:q=json.load(f)
    # Work with -8 times the ordinary trace on all parents; restore -1/8 below.
    D=Z(q['binary_matrix'])*num
    A=Z([list(map(int,q['raw_integer_covector']))])
    Y=A*D
    values=[str(Fraction(-int(x),int(den)*8)) for x in Y.entries()]
    report=dict(holdout_predictions={j:[str(Fraction(int(D[j,k]),int(den))) for k in range(24)] for j in (83,164)},seed=1709950,words=len(values),rank_of_sample_binary=D.rank(),pairings=values,
                nonzero_binary_entries=[sum(bool(D[i,j]) for i in range(262)) for j in range(24)])
    (DATA/'result.json').write_text(json.dumps(report,indent=2))
    print(report,flush=True)

if __name__=='__main__':
    {'prepare':row_basis,'evaluate':evaluations,'test':test}[sys.argv[1]]()

