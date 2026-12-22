"""Global four-plane MHV order-three septimal completion from the actual mixed sextic."""
from fractions import Fraction as Q
from itertools import combinations,combinations_with_replacement
from math import prod
from functools import cache
import json,random
import numpy as np
import seven_exact_sextic_read as V
import eight_unit_fock as U
A=V.A;P=V.P;T=A.T;m=T.m
def hard(l,t):
    L=T.four(l,t);R=np.zeros((4,12),dtype=object)
    # A full basis of both residual quotients with the prescribed symplectic Gram.
    ep=P.kernel(np.array(t,dtype=object).T);em=P.kernel(np.array(l,dtype=object).T)
    ip=P.rref(np.vstack((np.array(l,dtype=object).T,ep)).T)[1][2:]
    jp=P.rref(np.vstack((np.array(t,dtype=object).T,em)).T)[1][2:]
    R[:2,::2]=ep[[j-2 for j in ip]];R[2:,1::2]=em[[j-2 for j in jp]]
    R[2:]=P.reverse((R[:2]@P.J@R[2:].T).T)@R[2:]
    assert np.array_equal(R@P.J@R.T,A.M.L.J)
    return np.vstack((L,R))
def actual(l,t,neg=(0,1)):
    G=hard(l,t);L=G[:4];R=G[4:];W=A.M.L.J@R
    col=[2*i+(i not in neg) for i in range(6)]
    x=[A.S.N.det(np.vstack((L,W[list(ab)]))[:,col]) for ab in V.E.pairs]
    assert sum(bool(v) for v in x)==1
    # The nonzero minor is the pure, isotropic even/odd sheet. It is fixed
    # (up to a fourth power of a sign) by the residual symplectic star.
    i=next(j for j,v in enumerate(x) if v);jmask=sum(1<<a for a in V.E.pairs[i])
    mask=sum(jmask<<(4*s) for s in range(4));assert A.A.F.star(mask)==(mask,1)
    L,dl=V.integers(L);R,dr=V.integers(R);ab=V.E.pairs[i]
    vec=V.vectors(L,R,ab);ss=[A.S.pf(a+b) for a in [A.D.pp(G[:4],j) for j in range(6)] for b in [A.D.pp(G[:4],j) for j in range(6)]]
    den={k:dl**n*dr**2 for k,n in zip('TCDE',(4,6,8,8))}
    # tau vanishes on this isotropic detector. All primitive-linear subtractions vanish there.
    assert V.js[i]==0
    forms={k:np.array([Q(v,den[k]) for v in vs],dtype=object) for k,vs in vec.items()};forms['s']=np.array(ss,dtype=object)
    sol,_=V.V.inputs();tabs=V.J.tables();off=sum(len(s) for s in tabs[:2]);z=Q(0)
    for v,(degree,table) in zip(sol[off:off+len(tabs[2])],tabs[2]):
        if not v or degree!=4:continue
        cf=np.ones(720,dtype=object)
        for k,g in table:cf=cf*forms[k][V.C.pm(g)]
        z-=v*sum(cf)
    for a in V.J.tri[:10]:
        b=tuple(sorted(set(range(6))-set(a)))
        sides=[[ss[6*j+k] for j,k in combinations(h,2)] for h in (a,b)]
        mass=sum(sides[0]);assert mass and sum(sides[1])==mass
        src=sum(2*prod(v)-mass*sum(x*y for x,y in combinations(v,2)) for v in sides)
        z-=src*sum(forms['T'][36*j+6*k+h]**4 for j,k,h in (a,b))/(2*mass)
    return z*x[i]**4/m.br(l[neg[0]],l[neg[1]])**8
@cache
def match(ids):
    if not ids:return [()]
    a=ids[0]
    return [((a,b),)+rest for b in ids[1:] for rest in match(tuple(j for j in ids if j!=a and j!=b))]
def bases(t):
    edges={(i,j):m.br(t[i],t[j]) for i,j in combinations(range(6),2)}
    def tri(h):return prod(edges[q]**2 for q in combinations(h,2))
    return (sum(prod(edges[q]**4 for q in g) for g in match(tuple(range(6)))),
            sum(tri((0,i,j))*tri(tuple(k for k in range(1,6) if k not in (i,j))) for i,j in combinations(range(1,6),2)))
def dress(l,t,f,chi,detail=False):
    u=[m.br(chi,v) for v in l];entries=[]
    for i,j in combinations(range(7),2):
        fused=m.add(m.scale(t[i],u[i]),m.scale(t[j],u[j]))
        ts=[fused]+[v for k,v in enumerate(t) if k not in (i,j)]
        entries.append(m.br(t[i],t[j])*f(ts)/(m.br(l[i],l[j])*u[i]**2*u[j]**2))
    return entries if detail else sum(entries)
def run():
    counts={0:0,2:0}
    for w in combinations_with_replacement((-4,-2,0,2,4),6):
        if sum(w) in counts:counts[sum(w)]+=1
    assert counts[0]-counts[2]==2
    rows=[];values=[];frames=[]
    for seed in (137,142,306,739,182,911,1201):
        try:l,t=m.frame(6,seed);r=actual(l,t)
        except (ValueError,ZeroDivisionError):continue
        rows.append(bases(t));values.append(r);frames.append(seed)
        if len(frames)==4:break
    assert len(frames)==4
    co=P.reverse(np.array(rows[:2],dtype=object))@np.array(values[:2],dtype=object)
    assert all(sum(x*y for x,y in zip(co,row))==v for row,v in zip(rows,values))
    f=lambda t:sum(a*b for a,b in zip(co,bases(t)))
    res=[];chis=[(1,13),(7,-2),(13,5)]
    for seed in range(438,480):
        try:
            l,t=m.frame(7,seed);vals=[dress(l,t,f,chi) for chi in chis]
            chk=m.safe(l,t,3,lambda ll,tt,o:f(tt),271)
            controls=[]
            for n in (0,1):
                a=lambda tt:bases(tt)[n]
                vv=[dress(l,t,a,chi) for chi in chis]
                rr=m.safe(l,t,3,lambda ll,tt,o:a(tt),271)
                assert vv==[rr]*3 and rr
                controls.append(str(rr))
        except (ZeroDivisionError,ValueError):continue
        assert vals==[chk]*3
        perm=[3,2,6,1,4,0,5]
        assert dress([l[i] for i in perm],[t[i] for i in perm],f,chis[0])==chk
        res.append(dict(frame=seed,coefficient=str(chk),basis_controls=controls))
        if len(res)==4:break
    minor=rows[0][0]*rows[1][1]-rows[1][0]*rows[0][1];assert minor
    out=dict(sextic_frames=frames,sextic_values=list(map(str,values)),basis=['perfect matching [ij]^4','unordered 3+3 triangles [ij]^2'],fit=list(map(str,co)),minor=str(minor),weight_counts=counts,septimal=res)
    (P.root/'seven-mhv-global.json').write_text(json.dumps(out));print(out,flush=True)
if __name__=='__main__':run()
