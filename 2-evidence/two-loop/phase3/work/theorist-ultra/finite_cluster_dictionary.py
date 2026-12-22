"""Exact angular designs for binary ray splits, and unlabeled kinematic template ceilings."""
from five_ray_ward_sites import *
from functools import cache
from math import factorial
from collections import Counter

def points(t,swap):
    a=(1-t*t)/(1+t*t);b=2*t/(1+t*t)
    return sorted({(s*x,z*y) for x,y in ([(a,b),(b,a)] if swap else [(a,b)]) for s in (1,-1) for z in (1,-1)})
def design(swap):
    basis={};centers=[];chosen=[]
    for h in range(2,50):
        n=0
        for x,y in points(F(h),swap):
            v=[mod(x**i) for i in range(13)]+[mod(y*x**i) for i in range(12)]
            if pivot(basis,v):chosen.append([h,str(x),str(y)]);n+=1
        if n:centers.append([h,n])
        if len(basis)==25:break
    assert len(basis)==25;return centers,chosen
@cache
def tree(d):
    if d==1:return 1,()
    return min(((4 if a==d-a else 7)*tree(a)[0]*tree(d-a)[0],(a,d-a)) for a in range(1,d//2+1))
def run(save):
    u,wu=design(False);s,ws=design(True)
    assert len(u)==7 and len(s)==4
    table=[];by={}
    for n in range(4,10):
        total=0
        for k,base in ((4,4),(5,1)):
            if k>n:continue
            for v in combinations_with_replacement(range(1,n-k+2),k):
                if sum(v)!=n:continue
                orders=factorial(k)//prod(factorial(c) for c in Counter(v).values())
                per=prod(tree(d)[0] for d in v)
                count=base*orders*per;table.append([n,k,v,base,orders,per,count]);total+=count
        by[n]=total
    files=(Path(__file__),ROOT/'five_ray_ward_sites.py',ROOT/'cluster-center-orbits.json')
    z=dict(input_sha256={p.name:sha256(p.read_bytes()).hexdigest() for p in files},prime=P,equal_child_design=s,unequal_child_design=u,
           equal_rows=ws,unequal_rows=wu,trees={d:tree(d) for d in range(1,7)},unlabeled_templates=by,allocations=table)
    if save:(ROOT/'finite-cluster-dictionary.json').write_text(json.dumps(z,indent=2)+'\n',encoding='ascii')
    print(s,u,by,[(k,sum(row[-1] for row in table if row[0:2]==[9,k])) for k in (4,5)])
if __name__=='__main__':run('--save' in sys.argv)
