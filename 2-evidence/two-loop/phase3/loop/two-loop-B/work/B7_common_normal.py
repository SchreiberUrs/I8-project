"""Test an actual unraised marked-spinor coefficient against common-normal tomography."""
from B7_pair_current import get_rows
from B6_ordinary_3321 import encode_seed,combine_chunks,beta,SCALE
from B6_ordinary_check import decode
from B6_split_to_unit import mapped
from B5_soft_clifford_modules import masks,O,B as metric,sg,wedge
from functools import cache
from fractions import Fraction as F
from flint import fmpq_mat
from math import lcm
from collections import defaultdict
from pathlib import Path
from hashlib import sha256
import numpy as np,json,sys
R=Path(__file__).resolve().parent
@cache
def back(h):
    # Covectors at unshifted slot: complement the transported split hole word.
    tab={}
    for m in masks(8,h):
        u,s=mapped(m);b=255^u
        tab[b]=(m,s*sg(u,b)*(-1)**(h*(h-1)//2))
    return tab
def star(m):
    # Hodge map for the invariant split metric on S, eps_0...7 = 1.
    ids=[i for i in range(8) if m>>i&1];ys=[i^7 for i in ids];z=sum(1<<a for a in ys)
    sign=(-1)**sum(a>b for j,a in enumerate(ys) for b in ys[j+1:])
    for i in ids:sign*=int(metric[i,i^7])
    return 255^z,sign*sg(z,255^z)
@cache
def project(h):
    mm=masks(8,h);C=np.zeros((len(mm),56),int)
    for j in range(7):
        for s in range(8):
            q=wedge(O[j],2,np.eye(8,dtype=int)[s],1)
            for m,v in zip(masks(8,3),q):
                k,ss=star(m) if h==5 else (m,1)
                C[mm.index(k),8*j+s]+=v*ss
    M=fmpq_mat(C.tolist());assert M.rank()==56
    return M.inv()
def run(group,raised,which):
    row=get_rows(group,raised)[which]
    high={'3321':(3,3,2) if raised==1 else (3,3,1),'3111':(3,1,1),'3222':(2,2,3),'3210':(3,2,0)}[group]
    caps=tuple(8-2*n for n in high);bottom=2*raised-2;out=[]
    for mk,cap in enumerate(caps):
        hmark=cap+1
        if hmark not in (3,5):continue
        cert=[];rows={};blocks=defaultdict(dict)
        for chan in range(7):
            D=row.get(chan,{});den=lcm(*(v.denominator for v in D.values()));chunks=[]
            for k,v in D.items():
                keys,wt,ns=encode_seed(k,int(v*den));n=(k&255).bit_count();h=n+sum(ns)
                d=[8-((k>>(8*(j+1)))&255).bit_count()+ns[j] for j in range(3)]
                # Use spectators strictly inside their physical spaces; at the raised
                # low slot z h>bottom avoids the coupled graviton at the cutoff.
                ok=(d[mk]==hmark)&(ns[mk]>0)&(h>bottom)
                for j in range(3):
                    if j!=mk:ok=ok&(d[j]<caps[j])
                if not np.any(ok):continue
                W=np.array([int(SCALE*beta(i,n)) if i>n else 0 for i in range(9)])
                chunks.append((keys[ok],(-wt*ns[mk]*W[h])[ok]))
            for k,c in combine_chunks(chunks).items():
                word,phase=decode(k);j=8*(mk+1);val=(word>>j)&255;m,ss=back(hmark)[val]
                rest=word^(val<<j);blocks[rest][(chan,m)]=F(c*phase*ss,SCALE*den)
        I=project(hmark);mm=masks(8,hmark);bad=0
        for rest,d in blocks.items():
            mat=fmpq_mat([[d.get((i,m),0) and str(d[i,m]) or 0 for m in mm] for i in range(7)])*I.transpose()
            witness=next(((i,j,s,str(mat[i,8*j+s]-mat[j,8*i+s])) for i in range(7) for j in range(i) for s in range(8) if mat[i,8*j+s]!=mat[j,8*i+s]),None)
            if witness:
                bad+=1
                if not cert:cert.append(dict(unit_spectator_word=rest,indices_difference=witness,nonzero=[[i,m,str(v)] for (i,m),v in sorted(d.items())]))
        out.append(dict(mark=mk+1,hole_degree=hmark,interior_blocks=len(blocks),nonfactorizing=bad,witness=cert))
        print(group,raised,which,mk+1,len(blocks),bad,flush=True)
    p=R/f'B7-common-normal-{group}-{raised}-{which}.json';p.write_text(json.dumps(dict(group=group,raised=raised,row=which,marks=out,inputs={q.name:sha256(q.read_bytes()).hexdigest() for q in (Path(__file__),R/'B6_ordinary_3321.py',R/'B6_split_to_unit.py',R/'B7_pair_current.py')}),separators=(',',':'))+'\n')
if __name__=='__main__':run(sys.argv[1],int(sys.argv[2]),int(sys.argv[3]))
