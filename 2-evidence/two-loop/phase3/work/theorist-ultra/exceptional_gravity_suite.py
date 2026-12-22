"""Distinct complex sites, two independent cut recoils, and independent recursion orderings."""
from exceptional_gravity_check import box
from recoil_supergravity import guts,trees,MHV
from three_cut_susy import add,mat,neg,solve
from exceptional_tree_forest import spin_sum,sub
from fractions import Fraction as F
from pathlib import Path
from itertools import product
import random,hashlib,json,sys
def fixture(site,recoil):
    def make(n,a,t):
        assert n==4
        rng=random.Random(site)
        vv=[(1,k) for k in rng.sample(range(-27,29),9)]
        ext=[(v,tuple(rng.sample(range(-18,20),2))) for v in vv[:2]]
        ext+=solve(tuple(-x for x in spin_sum(ext)),*vv[2:4])
        if a==0:
            w=tuple(rng.sample(range(1,12),2))
            c=[(vv[4],w),(vv[5],w),(tuple(-i-j for i,j in zip(*vv[4:6])),w)]
        else:
            c=[(vv[4],tuple(rng.sample(range(-9,15),2)))]
            c+=solve(sub(tuple(-x for x in mat(ext[0])),mat(c[0])),*vv[5:7])
        L=ext[:a]+c
        ric=random.Random(recoil)
        shifted=[]
        for k in c:
            h,b=neg(k)
            shifted.append((tuple(v+t*d for v,d in zip(h,ric.sample(range(-9,12),2))),
                            tuple(v+t*d for v,d in zip(b,ric.sample(range(-9,12),2)))))
        base=ext[a:2]+shifted
        end=solve(tuple(-x for x in spin_sum(base)),*vv[2:4])
        R=ext[a:2]+end+shifted
        assert not any(spin_sum(L)) and not any(spin_sum(R))
        return L,R
    return make
def one(a,p,f,target):
    L,R=f(4,a,F(p));matches=[]
    for j in (3,7,11,13,17,23,31,41,43):
        perm=list(range(len(R)));random.Random(j).shuffle(perm)
        try:ans,m=guts(4,a,F(p),perm,f)
        except (ZeroDivisionError,ArithmeticError,TypeError):continue
        assert ans.denominator%p and (ans.numerator*target.denominator+ans.denominator*target.numerator)%p==0
        matches.append((j,m))
        if len(matches)==2:break
    assert len(matches)==2
    return dict(prime=p,permutations_terms=matches,residue=-target.numerator*pow(target.denominator,-1,p)%p)
def main():
    data=[]
    for site in (71,95,217):
        for a in (0,1):
            for recoil in (19,32):
                f=fixture(site,recoil);val,num=box(a,f);assert val and num==(144 if not a else 90)
                data.append(dict(site=site,small_side=a,recoil=recoil,box_terms=num,known_box=str(val),
                                 checks=[one(a,p,f,val) for p in (65521,65537)]))
    f=fixture(71,19);checks=[]
    for a in (0,1):
        R=f(4,a,F(17))[1];n=len(R)
        # Independently fix the propagator sign by reconstructing each extreme sector.
        for degree in (2,n-2):
            scalar,form=MHV(R,0 if degree==2 else 1)
            key=tuple(range(degree))
            direct=scalar*form[key]**8
            val=sum(C*g.get(key,0)**8 for C,g in trees(R,degree,True))
            assert direct==val and val
            checks.append((n,degree))
    here=Path(__file__).resolve().parent
    sources=[Path(__file__),here/'exceptional_gravity_check.py',here/'recoil_supergravity.py',here/'exceptional_tree_forest.py',
             here/'three_cut_susy.py',here.parents[1]/'loop'/'two-loop-A'/'work'/'A0005-cut-to-pole.json']
    rc=dict(actual_comparisons=4*len(data),MHV_normalizations=checks,results=data,
            inputs={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in sources})
    print(json.dumps(dict(comparisons=rc['actual_comparisons'],normalizations=checks),indent=2))
    if '--save' in sys.argv:(here/'exceptional-gravity.json').write_text(json.dumps(rc,indent=2)+'\n',encoding='ascii')
if __name__=='__main__':main()
