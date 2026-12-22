"""Resolve transverse angular spin by the commuting symplectic group of the eight flavours.

All dimensions are integers. Weyl characters at two finite primes determine
the branching multiplicities in an a priori complete highest-weight list.
"""
from collections import defaultdict
from functools import cache
from itertools import combinations_with_replacement
from math import prod
from random import Random
from time import process_time,perf_counter
import json
from cyclic_nine_grades import nmod_mat
from partial_jet_capacity import compute
from partial_shape_capacity import dimension_n,transpose,orthogonal_labels
from all_ward_menus import shapes,dimension,COST,ULTRA,read,check_stop

def subparts():
    return sorted((tuple(reversed(s)) for s in combinations_with_replacement(range(6),4)
                   if sum(s)%2==0),key=lambda x:(sum(x),x))

def det_signed(alpha,t,p):
    powers=[alpha[j]+4-j for j in range(4)]
    return int(nmod_mat([[(pow(x,k,p)-pow(x,-k,p))%p for k in powers] for x in t],p).det())

def gl_rows(s,e,p):
    return int(nmod_mat([[e[k] if 0<= (k:=s[i]-i+j)<=8 else 0 for j in range(5)] for i in range(5)],p).det())

@cache
def spdim(a):
    from fractions import Fraction
    u=[a[i]+4-i for i in range(4)];rho=[4,3,2,1]
    v=prod(Fraction(u[i],rho[i]) for i in range(4))
    v*=prod(Fraction(u[i]**2-u[j]**2,rho[i]**2-rho[j]**2) for i in range(4) for j in range(i+1,4))
    assert v.denominator==1
    return int(v)

def gl_to_sp(ss,aa,p):
    rng=Random(36521+p);xmat=[];ymat=[]
    while len(xmat)<len(aa)+12:
        check_stop();t=[rng.randrange(2,p-2) for i in range(4)]
        den=det_signed((0,0,0,0),t,p)
        if not den:continue
        xmat.append([det_signed(a,t,p)*pow(den,-1,p)%p for a in aa])
        e=[1]+[0]*8
        for x in t:
            for y in (x,pow(x,-1,p)):
                for j in range(8,0,-1):e[j]=(e[j]+y*e[j-1])%p
        ymat.append([gl_rows(s,e,p) for s in ss])
    x=nmod_mat(xmat,p);y=nmod_mat(ymat,p)
    red,rk=x.transpose().rref();assert rk==len(aa)
    ix=[next(j for j in range(red.ncols()) if red[i,j]) for i in range(rk)]
    sol=nmod_mat([xmat[i] for i in ix],p).solve(nmod_mat([ymat[i] for i in ix],p))
    assert x*sol==y
    out=[[int(z) for z in row] for row in sol.transpose().tolist()]
    for s,v in zip(ss,out):
        # Once the residue counts recover the full ordinary dimension,
        # nonnegativity leaves no room for a positive multiple of p.
        assert sum(n*spdim(a) for n,a in zip(v,aa))==dimension_n(transpose(s))
    return dict(zip(ss,out))

def main():
    st=perf_counter();tic=process_time();aa=subparts()
    as_shapes={a:tuple(sum(x>i for x in a) for i in range(5)) for a in aa}
    ss=sorted({s for w in range(2,11) for s in shapes(w)}|set(as_shapes.values()))
    C=gl_to_sp(ss,aa,1000003);assert C==gl_to_sp(ss,aa,1000033)
    jet=read(COST/'partial-jet-capacity.json')
    vs=sorted({tuple(nu) for x in jet['rows'] for nu,_,__,___ in x['terms']})
    raw0=compute(998244353,list(as_shapes.values()),vs);raw1=compute(1004535809,list(as_shapes.values()),vs)
    spins={};p,r=998244353,1004535809
    for i,a in enumerate(aa):
        sh=as_shapes[a];c=C[sh];assert c[i]==1 and not any(c[i+1:])
        for nu in vs:
            n=raw0[sh,nu];n+=p*((raw1[sh,nu]-n)*pow(p,-1,r)%r)
            assert n<=dimension_n(transpose(sh))*dimension_n(nu+(0,)*(5-len(nu)))<p*r
            n-=sum(q*spins[b,nu] for q,b in zip(c[:i],aa[:i]))
            assert 0<=n<=spdim(a)*dimension_n(nu+(0,)*(5-len(nu)));spins[a,nu]=n
    all_actual=sorted({s for w in range(2,11) for s in shapes(w)})
    lab=read(ULTRA/'rank-three-branch-atlas.json')['rows'][-1]
    B=orthogonal_labels(lab,all_actual,65521);assert B==orthogonal_labels(lab,all_actual,1009)
    beta=[tuple(b) for b in lab['beta']]
    M={};prim={};nang=0
    for w in range(2,11):
        atw=shapes(w)
        for j,b in enumerate(beta):
            M[w,b]=[sum(B[s][j]*C[s][i] for s in atw) for i in range(len(aa))]
    for w in (2,4,6,8,10):
        for b in beta:
            z=[m-t for m,t in zip(M[w,b],M.get((w+1,b),[0]*len(aa)))]
            assert min(z)>=0;prim[w,b]=z
    for row in read(ULTRA/'three-plane-jet-fibres.json')['rows'][-1]['rows']:
        nu,b,L,abs0,ells=row;nu,b=tuple(nu),tuple(b)
        if nu not in vs:continue
        for w,tar in zip((2,4,6,8,10),ells):
            assert sum(v*spins[a,nu] for a,v in zip(aa,prim[w,b]))==tar
            nang+=1
    for row in jet['rows']:
        sh=tuple(row['shape'])
        for nu,L,spin,_ in row['terms']:
            assert spin==sum(n*spins[a,tuple(nu)] for n,a in zip(C[sh],aa))
    out=dict(sp_weights=aa,label_types=beta,shapes=[dict(s=s,c=C[s],b=B[s]) for s in all_actual],
        internal=[[nu,[spins[a,nu] for a in aa]] for nu in vs],
        angular=[[w,b,v] for (w,b),v in prim.items()],angular_checks=nang,
        primes=[1000003,1000033],cpu_s=process_time()-tic,elapsed_s=perf_counter()-st)
    check_stop();(COST/'symplectic-angular-caps.json').write_text(json.dumps(out,separators=(',',':'))+'\n','ascii')
    print('symplectic types',len(aa),'shapes',len(all_actual),'angular checks',nang,'cpu',round(process_time()-tic,2),flush=True)
if __name__=='__main__':main()
