"""Complementary direct test on a space with one allowed affine vector defect."""
from direct_upper import ROOT, PACKET, AUDIT, DATA, SECOND, FIX, fixtures, flint
from pathlib import Path
from math import gcd
import gzip
import json
import numpy as np
import random
import struct
import sys
import subprocess
import zipfile
from concurrent.futures import ThreadPoolExecutor
from threading import get_ident

TARGET=DATA/'affine'
COLLAB=AUDIT.parent
NINE=COLLAB/'certificates'/'nine-leg-reference'
ORIGINAL=SECOND/'quartet-survey-2048'/'words.txt'

def matrix(path):
    with path.open('rb') as f:
        r,c=struct.unpack('<ii',f.read(8))
        return np.fromfile(f,dtype='<i8').reshape(r,c)

def pivot_columns(lib,rows):
    z,rank=lib.nmod_mat((np.asarray(rows,dtype=np.int64)%1009).tolist(),1009).rref()
    piv=[];k=0
    for i in range(rank):
        while not z[i,k]:k+=1
        piv.append(k);k+=1
    return piv

def low_system():
    meta=json.loads((NINE/'selected-system.json').read_text())
    # Read only marked soft-jet row labels. No four-plane or flux row enters the solve.
    labels=meta['row_labels'][:meta['low']]
    out=[];old=None
    for name,i in labels:
        if name!=old:
            block=matrix(SECOND/name);old=name
        out.append(block[i])
    return np.array(out),meta

def prepare():
    TARGET.mkdir(exist_ok=True)
    lib=flint()
    low,meta=low_system()
    words=[list(map(int,line.split())) for line in ORIGINAL.read_text().splitlines()]
    piv=pivot_columns(lib,low)
    assert len(piv)==1383 and len(words)==low.shape[1]
    pool=sorted(set(range(len(words)))-set(piv))
    free=random.Random(730950).sample(pool,8)
    # Sample eight free word positions without inspecting the strict or plane data.
    chosen=piv+free
    known=meta['word_ids']
    extras=[i for i in chosen if i not in known]
    raw=np.asarray(fixtures()[0][:364],dtype=np.int64)
    all_rows=np.asarray(fixtures()[0],dtype=np.int64)
    full_ids=json.loads((DATA/'indices.json').read_text())
    ward=np.load(FIX/'gram-affine-ward-6.npz')['mat']
    stack=np.vstack((raw,ward,all_rows[full_ids[364:]]))
    pr=pivot_columns(lib,stack.T)
    obs=[full_ids[364+i-364-len(ward)] for i in pr if i>=364+len(ward)]
    assert len(pr)==787 and pr[:364]==list(range(364))
    stats=dict(raw_words=len(words),pivot=piv,free=free,extra_unpublished=extras,rows=pr,additional_parent_ids=obs)
    (TARGET/'design.json').write_text(json.dumps(stats,separators=(',',':')))
    for name,ids in [('extra',extras),('all',chosen)]:
        (TARGET/f'{name}-words.txt').write_text('\n'.join(' '.join(map(str,words[j])) for j in ids)+'\n')
    print('raw words',len(words),'soft pivots',len(piv),'random free words',free,'unmeasured words',len(extras),'additional parent count',len(obs),flush=True)

def strict(g,diag):
    if len(g)==15:return 0
    soft=[0,4,5,6,7,8]
    if any(x not in soft for x in g[:2]):return 0
    target=list(g[:2]);v=-8640;hard=[(1,0),(0,1),(-1,-1)]
    for i in range(2,14,3):
        t=g[i:i+3];pos=[j for j in range(3) if t[j] in soft]
        if len(pos)!=1:return 0
        a,b=[hard[h-1] for h in t if h not in soft]
        v*=(-1)**pos[0]*(a[0]*b[1]-b[0]*a[1]);target.append(t[pos[0]])
    if sorted(target)!=soft:return 0
    perm=dict(zip(soft,target));seen=set()
    for i in soft:
        if i in seen:continue
        length=0
        while i not in seen:seen.add(i);i=perm[i];length+=1
        v*=sum(e**length for e in diag)
    return v

def solve():
    lib=flint();Z=lib.fmpz_mat;Q=lib.fmpq_mat
    z=json.loads((TARGET/'design.json').read_text());p=z['pivot'];f=z['free']
    low,meta=low_system(); A=low[:,p+f]
    divisor=np.gcd.reduce(A,axis=1);A=A//divisor[:,None]
    num,den=Q(Z(A[:,:len(p)].tolist())).solve(Q(Z((-A[:,len(p):]).tolist())),algorithm='dixon').numer_denom()
    nums=num.tolist()+[[int(den)*int(i==j) for j in range(len(f))] for i in range(len(f))]
    X=Z(nums)
    assert not any((Z(A.tolist())*X).entries())
    allrows=0
    for dr in ('quartet-survey-2048','generic-survey-2048'):
        for file in sorted((SECOND/dr).glob('r-*.bin')):
            block=matrix(file)[:,p+f]
            assert not any((Z(block.tolist())*X).entries()),file.name
            allrows+=len(block)
    words=[list(map(int,line.split())) for line in ORIGINAL.read_text().splitlines()]
    s=Z([[strict(words[j],cs) for j in p+f] for cs in [(1,-1,0),(1,1,-2)]])*X
    checks=dict(all_marked_rows=allrows,strict_rank=s.rank(),nonzero_strict_per_tensor=[any(s[k,j] for k in range(2)) for j in range(len(f))],den=str(den))
    with gzip.open(TARGET/'constraint-solutions.json.gz','wt') as out:
        json.dump([[str(v) for v in row] for row in X.tolist()],out,separators=(',',':'))
    (TARGET/'constraints.json').write_text(json.dumps(checks,indent=2))
    print('verified all',allrows,'raw marked equations on eight samples; rank of two strict flux reads:',s.rank(),flush=True)

def eval_raw():
    sys.path[:0]=[str(SECOND),str(ROOT)]
    from center_upper import frame
    inputs=fixtures()[1];z=json.loads((TARGET/'design.json').read_text())
    jobs=[('extra',i) for i in range(364)]+[('all',i) for i in z['additional_parent_ids']]
    def evaluate(item):
        name,i=item
        f=TARGET/f'working-{get_ident()}.bin';ans=TARGET/f'working-{get_ident()}.txt'
        f.write_bytes(frame(*inputs[i],-1))
        wordfile=TARGET/f'{name}-words.txt'
        r=subprocess.run([SECOND/'DualDotUpper.exe',f,wordfile,ans],capture_output=True)
        if r.returncode:
            if b'OverflowException' not in r.stderr:raise RuntimeError(r.stderr)
            subprocess.run([SECOND/'BigUpper.exe',f,wordfile,ans],check=True)
        return list(map(int,ans.read_text().split()))
    data=[]
    with ThreadPoolExecutor(max_workers=3) as pool:
        for i,row in enumerate(pool.map(evaluate,jobs)):
            data.append(row)
            if i%80==0:print('affine parent',i,flush=True)
    with gzip.open(TARGET/'raw-reads.json.gz','wt') as out:json.dump(data,out,separators=(',',':'))

def finish():
    lib=flint();Z=lib.fmpz_mat;Q=lib.fmpq_mat
    design=json.loads((TARGET/'design.json').read_text())
    checks=json.loads((TARGET/'constraints.json').read_text())
    meta=json.loads((NINE/'selected-system.json').read_text())
    known={j:k for k,j in enumerate(meta['word_ids'])}
    extras={j:k for k,j in enumerate(design['extra_unpublished'])}
    chosen=design['pivot']+design['free']
    with zipfile.ZipFile(COLLAB/'certificates'/'order3-diagnostics'/'D2-audit.zip') as f:
        archive=json.loads(gzip.decompress(f.read('d2-spin-rows.json.gz')))['ordinary']
    with gzip.open(TARGET/'raw-reads.json.gz','rt') as f:reads=json.load(f)
    with gzip.open(TARGET/'constraint-solutions.json.gz','rt') as f:X=Z([[int(v) for v in row] for row in json.load(f)])
    J=[[old[known[j]] if j in known else fresh[extras[j]] for j in chosen] for old,fresh in zip(archive,reads[:364])]
    H=(Z(J)*X).tolist();more=(Z(reads[364:])*X).tolist()
    rows,_=fixtures();ward=np.load(FIX/'gram-affine-ward-6.npz')['mat'].tolist()
    mat=rows[:364]+ward+[rows[i] for i in design['additional_parent_ids']]
    selected=design['rows'];selected=[i for i in selected if i<364+len(ward)]+list(range(364+len(ward),len(mat)))
    R=Z([mat[i] for i in selected])
    Y=H+[[0]*8]*len(ward)+more
    n,d=Q(R).solve(Q(Z([Y[i] for i in selected])),algorithm='dixon').numer_denom()
    assert Z(mat)*n==d*Z(Y)
    with gzip.open(PACKET/'d9-fixed-inputs.json.gz','rt') as f:q=json.load(f)
    D=Z(q['binary_matrix'])*n;v=Z([list(map(int,q['raw_integer_covector']))])*D
    from fractions import Fraction
    report=dict(pairings=[str(Fraction(-int(e),8*int(d)*int(checks['den']))) for e in v.entries()],binary_rank=D.rank(),nonzero_binary_entries=[sum(bool(D[i,j]) for i in range(262)) for j in range(8)])
    (TARGET/'result.json').write_text(json.dumps(report,indent=2));print(report)

if __name__=='__main__':
    {'prepare':prepare,'solve':solve,'evaluate':eval_raw,'test':finish}[sys.argv[1]]()

