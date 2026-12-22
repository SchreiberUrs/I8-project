"""Six diagonal negative supercharges on the strict, one-neutral residue of the physical charged Ward Hessian."""
from pure_form_charged_chart import *
from charged_killing_born import cs
from clebsch_nine_form_boundary import wgt
from functools import cache
N=[{31:1}]+[G['eps_contract'](j) for j in range(5)]
def can(k,Z):
    p=vec(k);par,X=Z;v=Q(1,k[4])
    if par:
        t={m:v*w for (i,m),w in X.items() if i==4}
        z=sums((1,X),(-1,{(i,m):a*b for i,a in p.items() for m,b in t.items()}))
        return 1,z
    H,C=X
    u={i:v*H.get((4,i),0) for i in range(11)};w=v*u[4]
    h=clean({(i,j):H.get((i,j),0)-p.get(i,0)*u[j]-p.get(j,0)*u[i]+p.get(i,0)*p.get(j,0)*w for i in range(11) for j in range(11)})
    c=sums((1,C),(-v,wedge(k,G['formcontract'](C,4))))
    return 0,(h,c)
def flat(Z):
    if Z[0]:return {(1,i,m):v for (i,m),v in Z[1].items()}
    a,b=Z[1];return {(0,i,j):x for (i,j),x in a.items() if i<=j}|{(2,m):v for m,v in b.items()}
def massless(k,Z):
    p=vec(k);par,X=Z
    if not par:
        H,C=X
        assert not ivec(k,C) and not sum(H.get((i,r.dual(i)),0) for i in range(11))
        assert all(not sum(v*H.get((r.dual(i),j),0) for i,v in p.items()) for j in range(11))
    else:
        z=[{m:x for (j,m),x in X.items() if j==i} for i in range(11)]
        assert not sums(*((1,G['gamma'](i,t)) for i,t in enumerate(z)))
        assert not sums(*((v,z[r.dual(i)]) for i,v in p.items()))
        assert all(not sums(*((v,G['gamma'](i,t)) for i,v in p.items())) for t in z)
def returns(k,Z):
    Z=can(k,Z);massless(k,Z);p=vec(k)
    @cache
    def cut(m):
        if not m:return Z
        j=m.bit_length()-1;s=cut(m^(1<<j))
        if not (bool(s[1]) if s[0] else any(s[1])):return 1-s[0],{} if not s[0] else ({},{})
        return can(k,G['charge'](p,N[j],s))
    return [flat(cut(m)) for m in range(64)]
def diag(K1,S1,K2,S2):
    D1=returns(K1,S1);D2=returns(K2,S2);out=defaultdict(Q);live=0
    for mask in range(64):
        A=D1[mask];B=D2[mask^63]
        if not A or not B:continue
        live+=1;sg=1;lp=0
        for j in range(6):
            if mask>>j&1:lp^=1
            elif lp:sg=-sg
        for i,u in A.items():
            for j,v in B.items():out[i,j]+=sg*u*v
    return clean(out),live
def pairdata(h,c,o,u,v,theta,rho,leg):
    F=wedge(h,c);kb,ks=hc.geom()[8+o],hc.geom()[9-o]
    Cb=sums(*((x,hc.exceptional(o,a)[8+o][1]) for a,x in enumerate(u) if x));Fb=wedge(kb,Cb)
    Cy=sums((-Q(1,8),ct.exterior({1<<a:x for a,x in enumerate(v) if x},ct.exterior(lift_cov(ks,theta),lift_cov(ks,rho)))));Fy=wedge(ks,Cy)
    H=[kb,ks];Z=[(0,({},Cb)),(0,({},Cy))];j=int(leg!=8+o)
    H[j]=tuple(a+b for a,b in zip(H[j],h));K=(Fb,Fy)[j];wt=(2,-2)[j];T=topH(F,K,wt);C=cs(F,K)
    assert all(wgt(m)==wt for m in C)
    Z[j]=0,(T,C);poles=2*(kb,ks)[j][4]*sum(a*b for a,b in zip(h,rho))
    D,n=diag(H[o],Z[o],H[1-o],Z[1-o]);return D,n,(Q(-2) if o==0 else Q(-1,128))/poles
def run(i=37,m=2,detail=True):
    d=json.loads((hc.HERE/'clebsch-regular-detector.json').read_bytes());rr,th,V,U,_=chart(d);h,c=list(fields(d,i))[m]
    print('ensemble, neutral mode, momentum, polarization entries',i,m,h,len(c),flush=True)
    for leg in (8,9):
        base={};zsummary=[]
        for j,(u,v) in enumerate(zip(U,V)):
            rho=rr[j//2];Z=ann((4,2,2,3),v,rho)
            for tag,theta in enumerate((th[j//2],Z)):
                t={};nst=[]
                for o in range(2):
                    z,n,fac=pairdata(h,c,o,u,v,theta,rho,leg)
                    t=sums((1,t),(fac,z));nst.append((len(z),n))
                if detail:print('leg, axis, variation, oriented sizes and live subset counts, sum',leg,j,tag,nst,len(t),Counter((a[0],b[0]) for a,b in t),flush=True)
                if tag:zsummary.append(len(t))
                else:base=sums((1,base),(1,t))
        print('merged leg',leg,'six-negative baseline',len(base),'sectors',Counter((a[0],b[0]) for a,b in base),'zero-volume sizes',zsummary,'first',list(base.items())[:1],flush=True)
if __name__=='__main__':
    import sys
    run(*map(int,sys.argv[1:]))
