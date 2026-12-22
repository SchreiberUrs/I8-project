"""Reconstruct a rational 4D contact that satisfies the full geometric three-dimensional equations."""
import json,sys
from fractions import Fraction
from math import isqrt,gcd
import numpy as np
import geometric_trace_map as M
root=M.root
def rat(a,m):
    bound=isqrt(m//2);u,v=m,a;r,s=0,1
    while v>bound:
        q=u//v;u,v=v,u-q*v;r,s=s,r-q*s
    if not s or abs(s)>bound or gcd(v,s)!=1 or (a*s-v)%m:return None
    return Fraction(v,s)
def primes():
    for p in range(30011,100000,2):
        if all(p%d for d in range(3,isqrt(p)+1,2)):yield p
def setup():
    recs=json.loads((root/'geometric-flag-basis.json').read_text())
    fs=json.loads((root/'four-flag-trace-certificate.json').read_text())['fixtures']
    old=json.loads((root/'geometric-trace-map.json').read_text())
    return recs,fs,old
def evaluate(recs,fs,coords,p):
    # Keep the same differential output coordinates at every prime.
    from math import comb
    D=[]
    for rec in recs:
        a,b=rec['a'],rec['b']
        for h in range(rec['geometric_multiplicity']):
            for j,w in enumerate(M.B.basis(a,b,h)):
                d=M.B.broken(w);k=pow(comb(a-b,j),-1,p);D.append([d.get(i,0)*k%p for i in coords])
    d=np.array(D,dtype=np.int64).T
    waves=[M.components(recs,f,p) for f in fs]
    return np.vstack([d@w%p for w in waves]),waves
def inject(recs,waves,p):
    labels=[(r['a']-r['b']-2*j) for r in recs for h in range(r['geometric_multiplicity']) for j in range(r['a']-r['b']+1)]
    W=np.stack(waves);rows=[];bounds=json.loads((root/'three-flag-trace-bound.json').read_text())['components']
    for r in bounds:
        s=r['weight'];idx=[i for i,z in enumerate(labels) if z==s]
        v=W[:,idx,:-1].reshape(len(waves),-1)
        _,cols,frames=M.rr(v,p)
        rows.append(dict(weight=s,rank=len(cols),bound=r['invariant_sections'],columns=cols,frames=frames))
    print('scalar frame ranks',[(r['weight'],r['rank'],r['bound']) for r in rows],flush=True)
    return rows
def main():
    recs,fs,old=setup();coords=old['broken_coords'];cols=old['pivots'];rows=old['selected'];n=len(cols)
    A,W=evaluate(recs,fs,coords,1009);r,piv,ss=M.rr(A,1009)
    assert cols==piv and ss==rows
    inj=inject(recs,W,1009)
    mod=1;xs=[0]*n;last=None;good=0;tested=[]
    for p in primes():
        try:A,_=evaluate(recs,fs,coords,p)
        except (AssertionError,ValueError):continue
        S=A[rows][:,cols+[96]];b,pi,_=M.rr(S,p)
        if pi!=list(range(n)):continue
        sol=b[:,-1];ok=not np.any((A[:,cols]@sol-A[:,-1])%p)
        if not ok:
            print('inconsistent on additional rows at',p,flush=True);break
        for i,v in enumerate(sol):xs[i]+=mod*((int(v)-xs[i])*pow(mod,-1,p)%p)
        mod*=p;rr=[rat(x,mod) for x in xs];tested.append(p)
        good=good+1 if last==rr and None not in rr else 0;last=rr
        if len(tested)%5==0:print('primes',len(tested),'bits',mod.bit_length(),'reconstructed',sum(q is not None for q in rr),flush=True)
        if good>=2:
            print('rational candidate',len(tested),'primes','support',sum(bool(q) for q in rr),'largest height',max(max(abs(q.numerator),q.denominator) for q in rr),flush=True)
            (root/'geometric-trace-solution.json').write_text(json.dumps(dict(columns=cols,solution=[str(v) for v in rr],primes=tested,injectivity=inj),indent=1))
            break
        if len(tested)>=65:break
if __name__=='__main__':main()
