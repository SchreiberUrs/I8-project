"""Check positivity of the selected eleven lifts in the one-affine-slot presentation."""
from itertools import combinations
from math import comb, factorial, prod
from collections import Counter
from pathlib import Path
import gzip
import json
import os
import sys

import numpy as np
from global_bound import HERE, NINE, D4, frozen_functions, read

def marked_line():
    lib,_=frozen_functions("d4_cycles.py")
    powers, parts = lib["powers"], lib["parts"]
    data=read(D4,"d4-characters.json")
    N=23
    exps=np.array([q for q in combinations(range(N),5) if sum(q)%N==0],dtype=np.int64).T
    modulus=1
    coeff=[[0]*(min(5,(7-j)//2)+1) for j in range(8)]
    bound=32*24*10000**8*comb(16,7)
    for p,_ in data["residues"]:
        root=next(pow(a,(p-1)//N,p) for a in range(2,p) if pow(a,(p-1)//N,p)!=1)
        roots=np.array([pow(root,i,p) for i in range(N)],dtype=np.int64)
        z=roots[exps];zi=roots[-exps%N]
        delta=np.ones(exps.shape[1],dtype=np.int64)
        for i in range(5):
            for j in range(5):
                if i!=j: delta=delta*(1-roots[(exps[i]-exps[j])%N])%p
        delta=delta*pow(N**4,-1,p)%p
        assert int(delta.sum())%p==1
        adj=(z.sum(axis=0)*zi.sum(axis=0)-1)%p
        cyc={}
        for r in range(1,9):
            w=roots[r*exps%N]
            h=powers(w,8,p)
            for t in range(7//r+1):
                e=3+t
                i=e//2
                char=(h[i+1]*w.sum(axis=0)-h[i+2] if e%2 else
                      (-1)**(r-1)*(h[i]*roots[-r*exps%N].sum(axis=0)-h[i-1]))
                cyc[r,r*t]=char%p
        traces=[0*delta for i in range(8)]
        for lam in parts(8):
            order=prod(r**n*factorial(n) for r,n in Counter(lam).items())
            f={0:np.ones_like(delta)*pow(order,-1,p)}
            for r in lam:
                g={}
                for i,v in f.items():
                    for t in range(0,8-i,r):
                        g[i+t]=(g.get(i+t,0)+v*cyc[r,t])%p
                f=g
            for i,v in f.items():traces[i]=(traces[i]+v)%p
        kos=powers(z,5,p,True)
        ghost=powers(np.array([roots[(-exps[i]-exps[j])%N] for i,j in combinations(range(5),2)]),7,p)
        for j,row in enumerate(coeff):
            for k,x in enumerate(row):
                vals=traces[7-j-2*k]*kos[k]%p*ghost[j]%p*adj%p*delta%p
                residue=int(vals.sum())%p
                row[k]+=modulus*((residue-x)*pow(modulus,-1,p)%p)
        modulus*=p
        if modulus>2*bound:break
    assert modulus>2*bound and all(0<=x<=bound for row in coeff for x in row)
    return [sum((-1)**k*x for k,x in enumerate(row)) for row in coeff]

def marked_shear():
    # Import the archived shear operators from the zip. The historical module
    # creates a relative night-rank4 directory at import. Confine that operation
    # to this working directory and remove the empty directory if newly created.
    archive=NINE/"nine-leg-reference-audit.zip"
    old_cwd=Path.cwd()
    scratch=HERE/"night-rank4"
    existed=scratch.exists()
    os.chdir(HERE)
    try:
        sys.path[:0]=[str(archive)+"/project/work/second-night",str(archive)+"/project"]
        import affine_geometry as geo
        import affine_shear as shear
        terms=geo.pos()
        chi=sum((1 if (l+p+1)%2==0 else -1)*v for l,j,t,k,s,h,ds in terms for p,v in enumerate(ds) if l+p<0)
        crossing=[]
        for l,j,t,k,s,h,ds in terms:
            p=-l
            if 1<=p<=6 and ds[p]:
                inc=shear.rank(k,p-1,s,h)
                out=shear.rank(k,p,s,h)
                assert inc+out==ds[p]
                crossing.append([l,j,k,ds[p],inc,out,0])
                print("marked crossing",crossing[-1],flush=True)
        return chi,crossing
    finally:
        os.chdir(old_cwd)
        if not existed and scratch.is_dir():
            scratch.rmdir()

def run():
    line=marked_line()
    assert line==[66357,232018,369604,346025,205421,77228,16911,1638]
    chi,cross=marked_shear()
    expected=json.loads((NINE/"affine-geometry-ranks.json").read_bytes())
    assert cross==expected['cross'] and chi==74
    correction=chi-sum(r[4] for r in cross)
    ceiling=sum((-1)**i*d for i,d in enumerate(line))-correction
    assert correction==1 and ceiling==1383
    return dict(marked_negative_line=line,geometric_negative_raw=chi,positive_geometric_diagonal=cross,
                correction=correction,affine_defect_ceiling=ceiling)

if __name__=="__main__":
    result=run()
    path=HERE/"marked-bound.json"
    if "--write" in sys.argv:path.write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")
    else:assert json.loads(path.read_bytes())==result
    print("Marked affine defect bound",result['affine_defect_ceiling'])

