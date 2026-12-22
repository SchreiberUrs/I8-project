"""On-contour check of the r^0, r^1, r^2 terms of the finite primitive.
R2 is built from the original four-index antisymmetrisation, independently
of the barred derivative of L. Gamma products are bare C Gamma^k.
"""
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import permutations
from math import prod
from random import Random
import json
from E0003_contact import AX,BASIS,PAIRS,SIG,add,blade,coordinates,ga,kernel,mv,pairing,scale
from E0003_engine import k1_numerator,k2_field

def negative(m): return [[-v for v in row] for row in m]

def bil(x,inds,y): return pairing(x,blade(inds,y))
def biv(x,y): return [[bil(x,(a,b),y) for b in AX] for a in AX]
def sparse(M): return [(i,j,x) for i,row in enumerate(M) for j,x in enumerate(row) if x]
def parity(seq): return (-1)**sum(a>b for i,a in enumerate(seq) for b in seq[i+1:])
PERMS=[(p,parity(p)) for p in permutations(range(4))]


def setup(t,tilt):
    l,b,_,eta,_=coordinates(t,tilt)
    mu=biv(l,l); mb=biv(b,b)
    ml=[[SIG[a]*SIG[i]*x for i,x in enumerate(row)] for a,row in enumerate(mu)]
    B=[[F(x,eta) for x in row] for row in mb]
    tangent=kernel([[pairing(b,ga(a,x)) for x in BASIS] for a in AX],32)
    return l,b,eta,ml,mb,B,tangent


def Wof(l,m,p):
    out=[[0]*32 for _ in AX]
    @lru_cache(None)
    def spin(i,c,d): return scale(blade((i,c,d),l),SIG[i]*SIG[c]*SIG[d])
    for a,i,u in sparse(m):
        for c,d,v in sparse(p):
            if len({i,c,d})==3: out[a]=add(out[a],scale(spin(i,c,d),u*v))
    return out


def anti_R2(l,eta,ml,mb,ps,pt):
    # Independent expansion of -16 Mbar^{a[b} P^{cd} P^{e]f} M_fb
    # with unit-weight antisymmetrisation on (b,c,d,e).
    weights=defaultdict(F)
    left=sparse(mb)
    for s,t,sg in [(sparse(ps),sparse(pt),1),(sparse(pt),sparse(ps),-1)]:
        for a,b,u in left:
            for c,d,v in s:
                for e,f,w in t:
                    inds=(b,c,d,e)
                    if len(set(inds))!=4: continue
                    for perm,sign in PERMS:
                        h,i,j,k=(inds[q] for q in perm)
                        if ml[f][h]:
                            tri=(i,j,k)
                            weights[a,tuple(sorted(tri))]+=F(-16*sg*sign*parity(tri)*u*v*w*ml[f][h],24*eta**3)
    out=[[0]*32 for _ in AX]
    for (a,tri),c in weights.items():
        if c: out[a]=add(out[a],scale(blade(tri,l),prod(SIG[i] for i in tri)*c))
    return out


def run(t=2):
    l,b,eta,ml,mb,B,tangent=setup(t,False)
    u=3  # contravariant translation, chosen to have nonzero quotient
    rng=Random(606)
    h=[rng.randint(-2,2) for _ in range(32)]
    j=[rng.randint(-2,2) for _ in range(32)]
    project=lambda v:mv(ml,v)
    def dPsi(vec,x,y):
        # Ambient lift Psi=-V-10 f.u(theta theta); derivative in lambda.
        return (-8*SIG[u]*sum(SIG[a]*SIG[k]*bil(l,(a,k),vec)*bil(x,(a,k,u),y) for a,k in PAIRS)
                -40*SIG[u]*bil(l,(u,),vec)*bil(x,(),y))
    def iPsi(vec,x):
        return -4*SIG[u]*sum(ml[a][k]*bil(vec,(a,k,u),x) for a,k in PAIRS)
    F0=[16*SIG[i]*SIG[u]*bil(l,(i,u),h) for i in AX]
    qF0=[16*ml[i][u] for i in AX]
    target=project([(-8 if a==u else 0) for a in AX])
    assert project(mv(B,qF0))==target and any(target)
    Z=[]; ds=[]; P=[]; de=[]; first=[]
    for r in tangent:
        p=biv(b,r)
        deta=2*sum(ml[a][i]*p[a][i] for a in AX for i in AX)
        db=[[F(2*p[a][i],eta)-F(deta*mb[a][i],eta**2) for i in AX] for a in AX]
        w=[scale(x,F(1,eta**2)) for x in Wof(l,mb,p)]
        if len(Z) in (0,1,13):
            c1=[scale(v,F(1,eta**2)) for v in k1_numerator(negative(mb),negative(p),l)]
            for n in range(32):
                assert not any(project([x[n]+2*y[n] for x,y in zip(c1,w)]))
        lf=[[2*bil(l,(i,),v) for i in AX] for v in w]
        assert all(not any(project([lf[a][i]+db[a][i] for a in AX])) for i in AX)
        a0=project([iPsi(v,h) for v in w]);a1=project(mv(db,F0))
        a2=project([dPsi(v,l,h) for v in w])
        assert not any(map(sum,zip(a0,a1,a2)))
        if any(a0) and any(a1) and any(a2):
            k=next((k for k in AX if a0[k] and a1[k] and a2[k]),None)
            if k is not None: first.append([len(Z),k,*map(str,(a0[k],a1[k],a2[k]))])
        Z.append(w);ds.append(db);P.append(p);de.append(deta)
    pairs=[]
    for ii,jj in [(0,1),(0,13),(1,13),(3,14),(7,18),(9,21)]:
        s,t1=ii,jj
        U,V=Wof(l,P[s],P[t1]),Wof(l,P[t1],P[s])
        dL=[add(scale(add(x,scale(y,-1)),F(2,eta**2)),
                 scale(add(scale(wt,de[s]),scale(ws,-de[t1])),F(-2,eta)))
            for x,y,ws,wt in zip(U,V,Z[s],Z[t1])]
        raw=anti_R2(l,eta,ml,mb,P[s],P[t1])
        # In bare exterior tensor units the untranslated first -16 tensor
        # has the opposite sign to the last A.6 form. Do not calibrate R
        # by that expression. The independent tangent-current C operator
        # has the same -2 conversion as its measured R1, fixing the descent.
        c2=k2_field(l,negative(mb),negative(P[s]),negative(P[t1]),eta)
        for n in range(32):
            assert not any(project([x[n]+y[n] for x,y in zip(raw,dL)])), (s,t1,n)
            assert not any(project([x[n]+2*y[n] for x,y in zip(c2,dL)])), (s,t1,n)
        aa=project([dPsi(scale(w,F(-1,2)),h,j) for w in c2])
        bb=project([dPsi(w,h,j) for w in dL])
        assert aa==bb
        if any(aa): pairs.append([ii,jj,next(str(x) for x in aa if x)])
    return dict(eta=str(eta),translation=u,barred_basis=len(tangent),unit_translation_projection=list(map(str,target)),
                three_nonzero_r1_terms=first[:2],r2_independent_pairs_checked=6,
                live_r2_translation_pairs=pairs)


if __name__=="__main__":
    print(json.dumps([run(t) for t in (1,2)],indent=2))
