"""Replay of five actual closed scalar columns with literal supercharges on five leg variables."""
from B9_quintic_gram import W,pairs,per,kin,H,C,TEST
from collections import defaultdict
from fractions import Fraction as Q
from itertools import product,combinations,combinations_with_replacement
from math import prod
from flint import fmpq_mat
import json,hashlib
from pathlib import Path

state={'+':{15:1},'-':{240:1},'s':H}
def sign(t):return (-1)**sum(i>j for k,i in enumerate(t) for j in t[k+1:])
def action(mask,index,insert):
    if bool(mask&(1<<index))==insert:return mask,0
    return mask^(1<<index),(-1)**(mask% (1<<index)).bit_count()
def coefficients(a,b):
    R={}
    for u in range(32):
        q=defaultdict(int)
        for h,(i,j) in enumerate(pairs):
            m,x=action(u,i,False);m,y=action(m,j,False)
            if x*y:q[m]+=x*y*b[h]
        for ot in (3,19):
            v=0
            for m,coef in q.items():
                for h,(i,j) in enumerate(pairs):
                    n,x=action(m,j,True);n,y=action(n,i,True)
                    if n==ot:v+=x*y*coef*a[h]
            R[u,ot]=v
    return R

def sorted_mask_phase(masks):
    seq=[k for m in masks for k in range(8) if m>>k&1]
    return sign(seq)
def patterns(typ):
    res={m:[] for m in TEST}
    for terms in product(*(state[s].items() for s in typ)):
        ms,vs=zip(*terms)
        occ=tuple(sum(1<<i for i in range(5) if ms[i]>>j&1) for j in range(8))
        if any(k.bit_count() not in (2,3) for k in occ):continue
        m=sum(1<<j for j,k in enumerate(occ) if k.bit_count()==3)
        if m in TEST:
            res[m].append((occ,prod(vs)*sorted_mask_phase(ms)*sorted_mask_phase([255,255,0,0,m])))
    return res

def mobius(aa,bb,pats):
    R=coefficients(aa,bb)
    return sum(TEST[m]*sum(v*prod(R[k,19 if m>>j&1 else 3] for j,k in enumerate(occ)) for occ,v in vs)
               for m,vs in pats.items())/(aa[0]**4*bb[pairs.index((2,3))]**4)
def main():
    cert=W/'B9-quintic-gram.json';s=json.loads(cert.read_bytes());spec=s['recipes']
    dat=[];cache={};gs=[]
    for seed in range(2340,2400):
        try:aa,bb=kin(seed)
        except AssertionError:continue
        v=[a*b for a,b in zip(aa,bb)]
        gs.append((seed,v));col=[]
        allval={}
        for word,edges in spec:
            r=0
            for perm in per:
                typ=tuple(word[k] for k in perm)
                if typ not in cache:cache[typ]=patterns(typ)
                if typ not in allval:allval[typ]=mobius(aa,bb,cache[typ])
                a=1
                for edge in edges:
                    idx=pairs.index(tuple(sorted(perm.index(i) for i in edge)));a*=v[idx]
                r+=a*allval[typ]
            col.append(r)
        dat.append(col)
        if len(dat)==12:break
    assert all(str(dat[j][i])==s['matrix'][i][j] for i in range(5) for j in range(5))
    edge_images=[tuple(pairs.index(tuple(sorted((p[i],p[j])))) for i,j in pairs) for p in per]
    def pol(pattern,masses):
        return sum(prod(masses[p[i]] for i in pattern) for p in edge_images)
    selected=[];pols=[]
    for E in combinations_with_replacement(range(10),6):
        vals=[pol(E,m) for _,m in gs]
        trial=fmpq_mat([v[:5] for v in pols+[vals]])
        if trial.rank()>len(pols):pols.append(vals);selected.append(E)
        if len(selected)==5:break
    A=fmpq_mat([v[:5] for v in pols]);M=fmpq_mat([[str(dat[j][i]) for j in range(5)] for i in range(5)])
    mixes=M*A.inv()
    assert mixes*fmpq_mat(pols)==fmpq_mat([[str(v[i]) for v in dat] for i in range(5)])
    out=W/'B9-quintic-gram-recheck.json'
    out.write_text(json.dumps(dict(samples=[p for p,_ in gs],orbit_monomials=selected,
         derived_polynomials=[[str(mixes[i,j]) for j in range(5)] for i in range(5)],
         denominator_units='common hard <12>^4 [34]^4 removed',
         inputs={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in
                 (Path(__file__),W/'B9_quintic_gram.py',cert)}),separators=(',',':'))+'\n',encoding='utf-8')
    print('literal Ward matrix',M.rank(),'orbit basis',selected,hashlib.sha256(out.read_bytes()).hexdigest())
if __name__=='__main__':main()
