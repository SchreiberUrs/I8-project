"""Conserving rank-three base points and common regular recoils for every five-to-three product."""
from fixed_harmonic_planes import H,PAT,bases,hc
from clebsch_principal_pencil import RHO,H as TARGET
from fractions import Fraction as Q
from itertools import product,combinations,permutations
from hashlib import sha256
from random import Random
from math import prod,lcm
import json,sys
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def scale(s,a):return tuple(s*x for x in a)
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def transpose(x):return list(zip(*x))
def det(A):return sum((-1)**sum(x>y for i,x in enumerate(p) for y in p[i+1:])*prod(A[i][j] for i,j in enumerate(p)) for p in permutations(range(len(A))))
def inverse(A):
    n=len(A);G=[list(map(Q,r))+[Q(i==j) for j in range(n)] for i,r in enumerate(A)]
    for k in range(n):
        i=next(j for j in range(k,n) if G[j][k]);G[k],G[i]=G[i],G[k];q=G[k][k];G[k]=[x/q for x in G[k]]
        for j in range(n):
            if k!=j:
                q=G[j][k];G[j]=[x-q*y for x,y in zip(G[j],G[k])]
    return [r[n:] for r in G]
def mat(X,Y):return [[dot(r,c) for c in transpose(Y)] for r in X]
def image(A,v):return tuple(dot(r,v) for r in A)
def run(save):
    ref=hc.HERE/'five-three-ordinary-exact.json';data=json.loads(ref.read_bytes())
    U=[tuple(Q(i==j) for j in range(4)) for i in range(4)];T=tuple(map(Q,TARGET));r,s=RHO
    h=[tuple(map(int,v)) for v in H];tot=tuple(map(int,__import__('numpy').array(PAT)@H))
    # H*,u0 in common annihilator of the two fixed charged recoils.
    n0=(4,1,0,0);assert dot(r,n0)==dot(s,n0)==0
    j,k=next((j,k) for j,k in combinations(range(4),2) if det(transpose([T,n0,U[j],U[k]])))
    bt=transpose([T,n0,U[j],U[k]]);ell=inverse(bt)[1];assert dot(ell,T)==0 and dot(ell,n0)==1
    parts=[tuple(sum(n*v[i] for n,v in zip(c,h)) for i in range(4)) for c in product(*(range(v+1) for v in PAT)) if any(c) and c!=PAT]
    b0=bases(4);info=sorted(set(tuple(z) for z,k in data['support']));out=[];allm=[];rng=Random(82357)
    for i,mode,t in info:
        u,v=b0[i];u,v=(u+t*v,v) if mode=='upper' else (u,v+t*u);u=tuple(map(int,u));v=tuple(map(int,v))
        w=next(x for x in U if det(transpose([tot,u,v,x])));B=transpose([tot,u,v,w]);bi=inverse(B);d=Q(det(B),det(bt))
        for trial in range(1024):
            W=[[1,0],[0,1]]
            for g in range(5):
                ix=rng.randrange(2);val=rng.choice([-3,-2,-1,1,2,3]);W[ix]=[a+val*b for a,b in zip(W[ix],W[1-ix])]
            C=[[d*W[0][0],d*W[0][1]],[Q(W[1][0]),Q(W[1][1])]]
            vec=[add(scale(c[0],U[j]),scale(c[1],U[k])) for c in transpose(C)]
            L=mat(transpose([T,n0]+vec),bi)
            masses=[dot(rho,image(L,p)) for p in parts for rho in RHO]
            if all(masses):break
        else:raise ValueError('center')
        assert det(L)==1 and image(L,tot)==T and image(L,u)==n0 and not dot(ell,image(L,v))
        hs=[image(L,p) for p in h];zz=[dot(ell,p) for p in hs];base=[add(p,scale(-z,n0)) for p,z in zip(hs,zz)]
        assert all(any(p) and dot(ell,p)==0 for p in base)
        assert any(det(transpose([n0]+list(c))) for c in combinations(base,3))
        assert all(dot(r,p)==dot(r,q) and dot(s,p)==dot(s,q) for p,q in zip(hs,base))
        assert not sum(c*z for c,z in zip(PAT,zz))
        out.append(dict(color_pair=(i,mode,t),center=[[str(x) for x in rr] for rr in L],centered_frequencies=[[str(x) for x in p] for p in hs],rank_three_frequencies=[[str(x) for x in p] for p in base],normal_components=list(map(str,zz)),minority_at_center=list(map(str,image(L,v))),trial=trial,least_absolute_recoil_pairing=str(min(map(abs,masses)))))
        allm+=masses
    rec=dict(reference_sha256=sha256(ref.read_bytes()).hexdigest(),target=TARGET,common_normal_vector=n0,common_normal_covector=list(map(str,ell)),recoils=RHO,centers=out,all_strict_and_base_pairing_checks=len(allm),least_absolute_recoil_pairing=str(min(map(abs,allm))),rule='p_i(t)=p_i(0)+t*z_i*u0; total held fixed. Both charged recoil pairings independent of t.')
    if save:(hc.HERE/'rank-three-quadratic-centers.json').write_text(json.dumps(rec,indent=2)+'\n',encoding='ascii')
    print('rank-three centers',len(out),'same tangent three-space annihilator',list(map(str,ell)),'nonzero proper subtotal pairings',len(allm),'smallest',min(map(abs,allm)),flush=True)
if __name__=='__main__':run('--save' in sys.argv)

