"""Evaluate a covariant D^11 F^9 boundary witness on the charged Clebsch Hessian, in a prime field."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
from charged_spin_reconstruction import *
from clebsch_fourier_margin import ordered_words
from itertools import permutations
from time import monotonic
from functools import lru_cache
import numpy as np
from random import Random
WITNESS=(6,5,3,0,3)
def modq(x,p):
    z=Q(x);return int(z.numerator)*pow(int(z.denominator),-1,p)%p
def mc(A,p):return {i:x for i,v in A.items() if (x:=modq(v,p))}
def wgt(m):return (m&31).bit_count()-((m>>5)&31).bit_count()
def ewed(v,x):
    return G['formwed_vec']({i:u for i,u in enumerate(v) if u},x)
def ivec(v,x):
    return sums(*((u,G['formcontract'](x,r.dual(i))) for i,u in enumerate(v) if u))
def ip(x,y):return pair(x,lower(y))
@lru_cache(None)
def shuffles(m,n):
    a=np.asarray(ordered_words(m),dtype=np.uint8);b=np.asarray(ordered_words(n),dtype=np.uint8)
    return (3*a[:,None,:]+b[None,:,:]).reshape(-1,8).T.copy()
@lru_cache(None)
def heads(rho,p):
    out=[]
    for o,ax in product(range(2),range(4)):
        bi=8+o;si=9-o;b=hc.geom()[bi];k=hc.geom()[si];s0=hc.exceptional(o,ax)
        cp=mc(s0[bi][1],p);fp=mc(ewed(b,cp),p)
        _,hh,cy=partner_seed(o,ax,rho)
        cy={m:x for m,x in mc(cy,p).items() if wgt(m)==-1}
        y=mc(ewed(k,cy),p);w=modq(Q(-2) if o==0 else Q(-1,128),p)
        out.append((b,k,fp,y,w))
    return out
def prepare(d,idx,p,check=False,charge=None,headlist=None,mass=None):
    rho=tuple(d['charged_recoil']['covector'] if mass is None else mass)
    plus=heads(rho if charge is None else tuple(charge),p) if headlist is None else headlist
    waves=list(fields(d,idx));h=[tuple(modq(v,p) for v in k) for k,c in waves]
    C=[mc(c,p) for k,c in waves];F=[mc(ewed(k,c),p) for k,c in zip(h,C)]
    # Remove the common f_4 and identify the residual two-form with its D* coefficients.
    J=[G['formcontract'](c,9) for c in C]
    e=np.array([[[ivec(h[k],ivec(h[j],z)).get(0,0)%p for k in range(9)] for j in range(9)] for z in J],np.int64)
    d2=np.array([[4*ct.exterior(u,v).get(15<<5,0)%p for v in J] for u in J],np.int64)
    pairsD=[(a,b) for a,b in combinations(range(4),2)]
    hahb=np.array([[[ (h[i][a]*h[j][b]-h[i][b]*h[j][a])%p for a,b in pairsD] for j in range(9)] for i in range(9)],np.int64)
    out=np.zeros((9,9,9,9,9),np.int64)
    rng=Random(912+idx);good=0
    for b,k,fb,y,score in plus:
        index=int(b[4]);mx=[tuple(x+v for x,v in zip(b,l)) for l in h]
        hs=[mc(ivec(l,y),p) for l in h]
        fx=[]
        for im in range(9):
            den=2*index*sum(x*v for x,v in zip(h[im],rho))%p
            cs1={m:v*pow(den,-1,p)%p for m,v in cs(F[im],fb).items()}
            fx.append(mc(ewed(mx[im],cs1),p))
        K=np.array([[ct.exterior(z,{(1<<a)|(1<<bb):1}).get(31|1024,0)%p for a,bb in pairsD] for z in fx],np.int64)
        K=(np.einsum('mf,ijf->mij',K,hahb)%p)*d2[None,:,:]%p
        L=np.array([[[ip(z,lc)%p for z in hs] for fe in F for lc in [mc(ivec(x,fe),p)]] for x in mx],np.int64)
        # K uses four times the horizontal exterior determinant; oriented direct ratio is checked below.
        out+=score*index*(K[:,:,:,None,None]*L[:,None,None,:,:]%p)
        if check:
            for _ in range(2500):
                m,A,B1,C1,D1,E1,F1,G1=rng.choices(range(9),k=8)
                red=int(K[m,A,B1])*int(L[m,E1,D1])*index
                red=red*int(e[C1,G1,D1])*int(e[D1,F1,C1])*int(e[F1,A,G1])*int(e[G1,D1,F1])%p
                if not red:continue
                v1=ct.exterior(ct.exterior(fx[m],F[A]),ivec(mx[m],F[B1])).get(2047,0)
                v2=ip(ivec(h[G1],ivec(mx[m],F[C1])),ivec(h[F1],ivec(mx[m],F[D1])))
                v3=ip(ivec(h[D1],y),ivec(mx[m],F[E1]))
                v4=ip(ivec(h[A],ivec(k,F[F1])),ivec(h[D1],ivec(k,F[G1])))
                assert (4*v1*v2*v3*v4+red)%p==0,(index,idx,red,v1*v2*v3*v4%p)
                good+=1
                if good>=16:break
    if check:assert good>=4,good
    return e,out%p
def evaluate(d,i,p,x,prepared):
    e,O=prepared;g,_=d['support'][i];m,n=map(tuple,d['margins'][g]);m0,*v=shuffles(m,n)
    u,w,j,a,b=x
    # 1/prod occupancy! converts the complete eight-label Bose sum to one occurrence of each ordered pair of scalar words.
    val=O[m0,v[0],v[1],v[4],v[j]].copy()
    for l,y,t in ((2,u,3),(3,w,2),(5,a,6),(6,b,5)):val=val*e[v[l],v[y],v[t]]%p
    return int(val.sum())*(-pow(4,-1,p))%p
def go(p=65537,cap=214,start=0):
    infile=hc.HERE/'clebsch-regular-detector.json';assert sha256(infile.read_bytes()).hexdigest()=='da3cd93d9842a8134cb48a281bca176f28fa7501668e6f605aaae2ffcaa7776e'
    for ref,pin in hc.PINS.items():assert sha256(ref.read_bytes()).hexdigest()==pin
    d=json.loads(infile.read_bytes());D=int(d['denominator']);st=monotonic();value=0;hits=0;rows=[]
    for i in range(start,min(cap,len(d['support']))):
        prep=prepare(d,i,p,check=i==start)
        val=evaluate(d,i,p,WITNESS,prep);rows.append(val);hits+=bool(val)
        value=(value+int(d['numerators'][i])*val)%p
        if (i+1)%32==0:print('completed',i+1,'elapsed',round(monotonic()-st,1),flush=True)
    print('prime',p,'rows',len(rows),'nonzero',hits,'first',rows[:6],'detector value',value*pow(D,-1,p)%p,'seconds',round(monotonic()-st,2),flush=True)
    return rows
if __name__=='__main__':
    import sys
    go(*map(int,sys.argv[1:]))
