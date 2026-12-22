"""Exact evaluated hard-Spin9 first hook on the three-frame orbit, with a constant physical tensor."""
from rank1_soft_origin_eval import *
from soft_jet_branch import kostant
from fractions import Fraction as F
from collections import defaultdict,deque
from itertools import combinations,product
from functools import cache
import math
pieces=[(0,),(1,),(2,),(3,)]+list(M.pairs)
vr=[tuple(int(i==j) for i in range(4)) for j in range(4)]+[(0,)*4]+[tuple(-int(i==j) for i in range(4)) for j in range(4)]
def cin(cm):return tuple(-sum(i in p for j,p in enumerate(pieces) if cm>>j&1) for i in range(4))
@cache
def coeffw(x):return tuple(sum(vr[a][b] for a in x) for b in range(4))
def sw(v):return sum(v[:3])-3*v[3]
def parity_l(x):return (-1)**sum(i>j for k,i in enumerate(x) for j in x[k+1:])
def lift(x,act,sym):
    out={}
    for i,k in enumerate(x):
        if k not in act:continue
        v,c=act[k];t=x[:i]+(v,)+x[i+1:]
        if not sym and len(set(t))<len(t):continue
        if not sym:c*=parity_l(t)
        M.add(out,tuple(sorted(t)),c)
    return out
@cache
def act_coeff(x,a,b,sym):
    return lift(x,{b:(a,1),a+5:(b+5,-1)},sym)
@cache
def act_ce(cm,a,b):return M.ceA_mask(cm,a,b)
@cache
def nilact(x,i,sym):
    if i<4:act={4:(i,1),5+i:(4,-1)}
    else:
        a,b=pieces[i];act={5+b:(a,1),5+a:(b,-1)}
    return lift(x,act,sym)
def coefA(v,a,b,sym):
    out={}
    for (cm,x),z in v.items():
        for k,l in act_ce(cm,a,b).items():M.add(out,(k,x),l*z)
        for k,l in act_coeff(x,a,b,sym).items():M.add(out,(cm,k),l*z)
    return out
def dce(v,sym):
    out={}
    for (cm,x),z in v.items():
        for k,b in M.ce_d(cm).items():M.add(out,(k,x),b*z)
        for i in range(10):
            t=M.wedge(1<<i,cm)
            if t:
                for k,b in nilact(x,i,sym).items():M.add(out,(t[0],k),t[1]*b*z)
    return out
def highest(r,signs,sym):
    lam=(2,0,0,0) if sym else tuple(int(i<r) for i in range(4))
    rho=(7,5,3,1);order=sorted(range(4),key=lambda i:-(2*lam[i]+rho[i])*signs[i])
    w=tuple(((2*lam[i]+rho[i])*signs[i]-rho[j])//2 for j,i in enumerate(order))
    cm=0
    for a,p in enumerate(pieces):
        v=[signs[i]*int(j in p) for i,j in sorted((i,j) for j,i in enumerate(order))]
        if next(t for t in v if t)<0:cm|=1<<a
    x=tuple(sorted(order.index(i)+(0 if signs[i]>0 else 5) for i in range(r)))
    if sym:x=(x[0],x[0])
    assert tuple(sum(z) for z in zip(cin(cm),coeffw(x)))==w
    assert not dce({(cm,x):1},sym)
    return w,cm.bit_count(),{(cm,x):1}
def join(v,piv):
    a={k:F(z) for k,z in v.items()}
    while a:
        key=min(a)
        if key not in piv:
            v=M.primitive(a)
            piv[key]={k:F(z,v[key]) for k,z in v.items()};return v
        old=piv[key];z=a[key]
        for k,x in old.items():M.add(a,k,-z*x)
    return None
@cache
def crep(r,sym,q,j,low):
    piv={};bases=[]
    for signs in product((-1,1),repeat=4):
        w,h,v=highest(r,signs,sym)
        if h!=q or -sum(w)!=j:continue
        todo=deque([(w,v)])
        while todo:
            w,v=todo.popleft()
            if sw(w)<low:continue
            v=join(v,piv)
            if v is None:continue
            bases.append((w,v))
            for a in range(3):
                u=list(w);u[a]-=1;u[a+1]+=1
                if sw(u)>=low:
                    f=coefA(v,a+1,a,sym)
                    if f:todo.append((tuple(u),f))
    return bases
def act_all(v,a,b,sym):
    out={}
    for (s,cm,x),z in v.items():
        for k,c in spinA(s,a,b).items():M.add(out,(k,cm,x),c*z)
        for k,c in act_ce(cm,a,b).items():M.add(out,(s,k,x),c*z)
        for k,c in act_coeff(x,a,b,sym).items():M.add(out,(s,cm,k),c*z)
    return out
@cache
def full_basis(r,sym,q,j,D):
    C=crep(r,sym,q,j,D-7);pre=[];cs=[]
    for v in ker_spin():
        w=scalarweight(next(iter(v)))
        for wc,c in C:
            if w+sw(wc)!=D:continue
            col={(s,cm,x):u*z for s,u in v.items() for (cm,x),z in c.items()}
            pre.append(col);cs.append({(a,)+k:z for a in range(3) for k,z in act_all(col,a,3,sym).items()})
    out=[]
    for comb in M.kernel(cs):
        el={}
        for i,z in comb.items():
            for k,u in pre[i].items():M.add(el,k,z*u)
        out.append(el)
    return out
pairdual=(1,0,2)
@cache
def diagspin(s,f):
    v={(s,0):1}
    def comp(a,b):
        out={}
        for k,c in spinA(s,b,a).items():
            for k2,d in spinA(k,a,b).items():M.add(out,k2,c*d)
        return out
    a=comp(f,3);b=comp(3,f)
    for k,z in b.items():M.add(a,k,-z)
    assert set(a)<={s}
    return a.get(s,0)
from internal_rank_one_m4_hook_pilot import E
def apply_hook(v,sym):
    out={}
    for f in range(3):
        for c in range(4):
            if f==c:
                dv={}
                for (s,cm,x),val in v.items():
                    wc=tuple(a+b for a,b in zip(cin(cm),coeffw(x)))
                    z=diagspin(s,f)+wc[f]-wc[3]
                    if z:dv[(s,cm,x)]=z*val
            else:dv=act_all(v,c,f,sym)
            for a,b in M.pairs:
                hh=E['hookce'](c,a,b)
                for (s,cm,x),z in dv.items():
                    t=chi(s,pairdual[f],a,b)
                    if t:
                        for hm,coef in hh.items():
                            u=M.wedge(hm,cm)
                            if u:M.add(out,(t[0],u[0],x),z*t[1]*u[1]*coef)
    return out
def metric(x,sym):
    # Monomials of Sym2 of the unitary vector have norm 1 or 1/2.
    return (2 if x[0]==x[1] else 1) if sym else 1
def dot(v,u,sym):
    if len(v)>len(u):v,u=u,v
    return sum(z*u.get(k,0)*metric(k[2],sym) for k,z in v.items())
def compute(r,sym,q,j,D):
    S=full_basis(r,sym,q,j,D);T=full_basis(r,sym,q+2,j+3,D-1)
    print('source and target',len(S),len(T),flush=True)
    mat=[];piv={}
    for k,v in enumerate(S):
        h=apply_hook(v,sym)
        # Harmonic projection can be tested by all target evaluation pairings.
        col=[dot(h,u,sym) for u in T];mat.append(col)
        join({i:z for i,z in enumerate(col) if z},piv)
        if len(piv)==len(T):break
    print('rank',len(piv),flush=True)
    return dict(r=r,symmetric=sym,q=q,j=j,D=D,source=len(S),target=len(T),rank=len(piv),columns=mat)
if __name__=='__main__':
    r,sym,q,j,D=map(int,sys.argv[1:])
    ans=compute(r,bool(sym),q,j,D)
    (root/f'stiefel-hook-{r}-{sym}-{q}-{j}-{D}.json').write_text(json.dumps(ans,indent=1))
