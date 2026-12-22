"""Exact multivariate charged solution and charged Killing-spinor compensation on a finite Clebsch background."""
from charged_killing_born import *
from charged_recoil_ward import oldspin
from itertools import product
from math import prod
from time import monotonic
def sums(*a):return s.add(*a) if a else {}
def hact(H,F):
    out=defaultdict(Q)
    for (a,b),c in H.items():
        j=r.dual(b)
        for m,v in G["formcontract"](F,j).items():
            if not m>>a&1:out[m|1<<a]+=c*v*(-1)**((m% (1<<a)).bit_count())
    return clean(out)
def tr(H):return sum(H.get((a,r.dual(a)),0) for a in range(11))
def div(q,F):return sums(*((u,G['formcontract'](F,r.dual(i))) for i,u in enumerate(q) if u))
def hstress(H,F,K):
    aa=[hact(H,G["formcontract"](F,i)) for i in range(11)]
    bb=[lower(G["formcontract"](K,i)) for i in range(11)]
    return clean({(i,j):-pair(aa[i],bb[j])-pair(aa[j],bb[i]) for i in range(11) for j in range(11)})
def fluxT(F,ep):
    if not F or not ep:return {}
    fs=G["slash"](F,ep);out={}
    for i in range(11):
        z=sums((Q(1,12),G["gamma"](r.dual(i),fs)),(-Q(1,4),G["slash"](G["formcontract"](F,i),ep)))
        out.update({(i,j):v for j,v in z.items()})
    return out
def momentum(p,h,i):return tuple(x+int(i)*y for x,y in zip(p,h))
def sub(z,e):return tuple(x-y for x,y in zip(z,e))
def inc(K,x,c=1):
    for k,v in x.items():K[k]+=c*v
def partner_seed(ori,axis,rho):
    sid=9-ori;h=hc.geom()[sid];p=vec(h)
    rotor={1<<(5+i)|1<<9:Q(x,2) for i,x in enumerate(rho) if x}
    ep=sums((1,{0:Q(1)}),(-1,G["slash"](rotor,{0:Q(1)})))
    psi=oldspin(hc.exceptional(ori,axis)[sid][1])
    hh,C=physical(h,*G['q_odd'](p,ep,psi));H={}
    for (i,j),t in hh.items():H[i,j]=H[j,i]=t
    T=defaultdict(Q)
    for (i,j),v in H.items():
        for a,x in upper_pull({1<<i:1},rho).items():
            for b,y in upper_pull({1<<j:1},rho).items():T[a.bit_length()-1,b.bit_length()-1]+=v*x*y
    return sid,clean(T),upper_pull(C,rho)
def solve(idx,ori,axis,cap,d=None,partner=False):
    if d is None:d=json.loads((hc.HERE/'clebsch-regular-detector.json').read_text())
    g,j=d['support'][idx];m,n=map(tuple,d['margins'][g]);rho=d['charged_recoil']['covector']
    E=[tuple(int(k==i or k==3+r) for k in range(6)) for i,r in product(range(3),repeat=2)]
    waves=list(fields(d,idx));pp=[h+(0,)*6 for h,c in waves];F=[wedge(p,c) for p,(h,c) in zip(pp,waves)]
    om={0:Q(1)};lam=[sums((Q(1,4),G['slash'](c,om))) for h,c in waves]
    if partner:b,h0,cb=partner_seed(ori,axis,rho)
    else:b=8+ori;h0={};cb=upper_pull(hc.exceptional(ori,axis)[b][1],rho)
    k=rotmom(hc.geom()[b],rho);first=G['q_even'](vec(k),om,h0,cb)
    t0=next(i for i,x in enumerate(k) if x);xi0=clean({m:-first.get((t0,m),0)/Q(k[t0]) for m in range(32)})
    assert not sums((1,first),(1,{(i,m):v*t for i,v in enumerate(k) for m,t in xi0.items()}))
    cur={(0,)*6:(k,h0,cb,wedge(k,cb),xi0)};stat=Counter();st=monotonic()
    for z in sorted((z for z in product(*(range(a+1) for a in m+n)) if 0<sum(z[:3])==sum(z[3:])<=min(cap,7)),key=lambda z:(sum(z),z)):
        degree=sum(z[:3]);prev={i:cur[zz] for i,e in enumerate(E) if (zz:=sub(z,e)) in cur}
        i0=next(iter(prev));q=momentum(prev[i0][0],pp[i0],1);sq=dot(q,q);assert sq
        JJ=defaultdict(Q);HH=defaultdict(Q);corr=defaultdict(Q)
        for i,(qi,H,C,fi,xi) in prev.items():
            assert q==momentum(qi,pp[i],1)
            if fi:
                inc(HH,stress(F[i],fi));inc(JJ,cs(F[i],fi),-1)
            if H:
                flow=sums((Q(tr(H),2),F[i]),(-1,hact(H,F[i])))
                inc(JJ,div(q,flow));inc(corr,fluxT(hact(H,F[i]),om),-Q(1,2))
                hp=clean({a:sum(H.get((a,b),0)*pp[i][r.dual(b)] for b in range(11)) for a in range(11)})
                inc(corr,{(a,j):v*x for a,v in hp.items() for j,x in lam[i].items()},-Q(1,2))
            if H or C:inc(corr,G['q_even'](vec(qi),lam[i],H,C))
            if xi:inc(corr,fluxT(F[i],xi))
        for i,e in enumerate(E):
            for j,f in enumerate(E):
                ij=sub(sub(z,e),f)
                if ij not in cur or not cur[ij][1]:continue
                H=cur[ij][1]
                if i<=j:inc(HH,hstress(H,F[i],F[j]),Q(1,2) if i==j else 1)
                inc(corr,fluxT(hact(H,F[i]),lam[j]),-Q(1,2))
        HH,JJ=clean(HH),clean(JJ)
        assert not div(q,JJ)
        assert not any(sum(q[r.dual(i)]*HH.get((i,j),0) for i in range(11)) for j in range(11))
        t=Q(tr(HH),9);H=clean({(i,j):-(HH.get((i,j),0)-int(i==r.dual(j))*t)/sq for i in range(11) for j in range(11)})
        C={i:-v/sq for i,v in JJ.items()};f=wedge(q,C)
        R=sums((1,G['q_even'](vec(q),om,H,C)),(1,corr));rem,sig=flattr(q,R)
        if rem:
            print("non-gradient",idx,ori,axis,z,"components",len(rem),"first",next(iter(rem.items())),flush=True)
            raise ArithmeticError("linearized Killing equation")
        xi=sums((-1,sig));cur[z]=(q,H,C,f,xi)
        stat[degree,"keys"]+=1;stat[degree,"H"]+=bool(H);stat[degree,"C"]+=bool(C);stat[degree,"comp"]+=bool(xi)
    print("ensemble, orientation, axis, partner",idx,ori,axis,partner,"degrees [keys,H,C,compensator]",[[stat[k,s] for s in ('keys','H','C','comp')] for k in range(1,cap+1)],"seconds",round(monotonic()-st,2),flush=True)
    return cur
if __name__=="__main__":
    import sys
    solve(*(map(int,sys.argv[1:5])),partner='--partner' in sys.argv)

