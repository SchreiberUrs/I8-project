"""Build additional determinant-one centers for the four strict polarization planes."""
from itertools import product,combinations
from random import Random
from time import process_time
import json
from joint_upper_currents import COST,ULTRA,read,check_stop
from rank_three_quadratic_center import (H,PAT,bases,TARGET,transpose,det,inverse,add,scale,
    mat,image,dot,RHO,Q)
from rank_three_aligned_centers import show

def make(plane,t,s):
    assert 1-t*s
    U=[tuple(Q(i==j) for j in range(4)) for i in range(4)]
    h=[tuple(map(int,z)) for z in H];total=tuple(sum(m*v[i] for m,v in zip(PAT,h)) for i in range(4))
    T=tuple(map(Q,TARGET));a=scale(Q(1,21),U[0]);u0=(-4,0,2,3);ell=(0,-Q(1,2),0,Q(1,3))
    w=next(x for x in U if det(transpose([T,u0,a,x])));bt=transpose([T,u0,a,w])
    orig1,orig2=bases(4)[plane];u=tuple(map(int,orig1+t*orig2));v=tuple(map(int,s*orig1+orig2))
    q=next(x for x in U if det(transpose([total,u,v,x])));B=transpose([total,u,v,q])
    bi=inverse(B);d=Q(det(B),det(bt));rng=Random(147395+1000*plane+74*t+3*s)
    parts=[tuple(sum(n*v[i] for n,v in zip(c,h)) for i in range(4))
           for c in product(*(range(v+1) for v in PAT)) if any(c) and c!=PAT]
    for trial in range(80):
        b=scale(d,w)
        for x in (T,u0,a):b=add(b,scale(rng.randint(-9,9),x))
        C=mat(transpose([T,u0,a,b]),bi);hs=[image(C,y) for y in h]
        zs=[dot(ell,y) for y in hs];ps=[add(y,scale(-z,u0)) for y,z in zip(hs,zs)]
        masses=[dot(r,image(C,x)) for x in parts for r in RHO]
        if all(masses) and all(any(y[2:]) for y in ps):break
    else:raise ValueError((plane,t,s))
    assert det(C)==1 and image(C,total)==T and image(C,u)==u0 and image(C,v)==a
    assert all(not dot(r,u0) and not dot(r,T) for r in RHO) and sum(z*n for z,n in zip(zs,PAT))==0
    assert all(not dot(ell,v) for v in ps)
    assert any(det(transpose([u0,*cols])) for cols in combinations(ps,3))
    return dict(color_pair=[plane,t,s],center=show(C),centered_frequencies=show(hs),
        rank_three_frequencies=show(ps),normal_components=list(map(str,zs)),minority_at_center=list(map(str,a)),
        trial=trial,minmass=str(min(map(abs,masses))),checked_masses=len(masses))
def main():
    start=process_time();centers=[]
    shears=[(1,-1),(-1,1),(1,2),(2,1),(-1,-2),(-2,-1),(2,-1),(-1,2),(0,-3),(3,0)]
    for t,s in shears:
        for i in range(4):
            check_stop();centers.append(make(i,t,s))
    file=COST/'extended-color-centers.json';check_stop()
    file.write_text(json.dumps(dict(centers=centers,cpu_s=process_time()-start),separators=(',',':'))+'\n','ascii')
    print(len(centers),'centers; CPU',round(process_time()-start,2))
if __name__=='__main__':main()
