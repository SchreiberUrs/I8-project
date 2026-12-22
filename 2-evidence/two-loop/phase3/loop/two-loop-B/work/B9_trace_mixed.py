"""Actual five-by-seven binary on the cubic one-leg trace of the first fifth-longitudinal layer."""
from B9_mixed_jet import W,U,ez,dot,add,scale,det,evaluate,sha256,json,fmpz_mat
from itertools import combinations
from math import gcd
from fractions import Fraction as Q
from pathlib import Path
from random import Random
def geometry(seed):
    rng=Random(seed)
    while True:
        h=[tuple(rng.randint(-1,1) for t in range(4)) for j in range(9)]
        h.append(scale(add(*h),-1))
        if len(set(h))<10 or any(not any(v) for v in h) or fmpz_mat(h[:4]).rank()<4:continue
        if any(not any(add(h[i],h[j])) for i,j in combinations(range(10),2)):continue
        return h
def hard(h,a=0,b=1):
    for r,s in combinations(range(4),2):
        if fmpz_mat([h[a],U[r][:4],h[b],U[s][:4]]).det():return a,r,b,s
    raise ValueError('dependent hard pair')
def trace(h,c,theta,rad=1,choice=0):
    a,r,b,s=theta
    hh=[tuple(z)+(rad*k,) for z,k in zip(h,c)]
    ff=[];zz=[]
    for i,hi in enumerate(h):
        if i==a or i==b:continue
        options=[j for j,x in enumerate(hi) if x];piv=options[choice%len(options)]
        wp=list(scale(ez,hi[piv]));wp[piv]=-rad*c[i]
        assert dot(wp,hh[i])==0
        w=[ez]*10;w[a]=U[r];w[b]=U[s];w[i]=tuple(wp)
        ff.append((hh,w,i));zz.append(hi[piv])
    return ff,zz
def calculate(h,c,theta,rad=1,choice=0):
    frames,norm=trace(h,c,theta,rad,choice)
    return [Q(x,k) for x,k in zip(evaluate(frames),norm)]
def main():
    rr=[]
    for seed in (53,71):
        h=geometry(seed);theta=hard(h)
        cs=[]
        for i in range(4,9):
            c=[0]*10;c[i]=1;c[-1]=-1;cs.append(c)
        cs+= [[x[0] for x in h]]
        jobs=[];blocks=[]
        for c in cs:
            f,n=trace(h,c,theta);jobs.extend(f);blocks.append(n)
        vals=iter(evaluate(jobs));rows=[[Q(next(vals),d) for d in block] for block in blocks]
        assert list(vals)==[]
        one=calculate(h,cs[0],theta,2);zero=calculate(h,cs[0],theta,0)
        assert not any(zero) and one==[2*x for x in rows[0]]
        changed=calculate(h,cs[0],theta,choice=1)
        r=dict(seed=seed,h=h,hard=theta,transverse_labels=cs,raw_trace=[str(sum(v)) for v in rows],terms=[[str(x) for x in z] for z in rows],
            alternate_first_pivot=str(sum(changed)))
        rr.append(r)
        print(seed,theta,r['raw_trace'],r['alternate_first_pivot'],flush=True)
    f=W/'B9-trace-mixed.json';f.write_text(json.dumps(dict(tables=rr,inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in
          (Path(__file__),W/'B9_mixed_jet.py',W/'B9-mixed-jet.json')}),separators=(',',':'))+'\n')
    print(sha256(f.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':main()
