"""Compare irreducible PBW reconstruction with the full chiral contact at a shared weight."""
import json,sys
from functools import cache
import numpy as np
import B5_fourspan_cluster_five as C
import B5_rotation_calibration as Q
from seven_gram_rectangle_hook_fibre import highest_basis,root_action
from geometric_trace_map import rr
L,E,M,P=C.L,C.L.E,C.M,C.P
shape=(2,1,1)
def fword(w,v):
    for i in w:v=L.lower_f(v,i)
    return v
def tword(w,v):
    for i in w:v=L.lower_t(v,i)
    return v
def addmap(to,a,v):
    for k,b in v.items():E.add(to,k,int(a)*int(b))
def make_high(nu):
    w=[2*x-y for x,y in zip(shape,nu)]
    terms,vs=highest_basis(sum(w[:2]),sum(w)//2,23,w[0]);assert len(vs)==1
    V,H=Q.chiral_basis('hook')
    @cache
    def cw(word):
        vv=V
        for j in word:
            new=np.zeros_like(vv)
            for k,row in enumerate(vv):
                z={int(i):int(row[i]) for i in np.flatnonzero(row)}
                for m,b in root_action(z,j,False).items():new[k,m]=b%P
            vv=new
        return vv
    seed={(7,1):1};out={};v={}
    pairs=[(a,b,c) for (a,b,_,_),c in zip(terms,vs[0]) if c]
    for a,b,c in pairs:
        ta,tb=tword(a,seed),tword(b,seed)
        for i,x in ta.items():
            for j,y in tb.items():
                E.add(out,i+j,c*x*y);E.add(out,j+i,c*x*y)
    for n in (4,8,12,16,20):
        k=(n-4)//4
        for mask in E.head((k+2,k+2,k,k),nu):
            for a,b,c in pairs:
                x,y=cw(a),cw(b)
                E.add(v,mask,c*(Q.theta_read(x,H,mask,y)[0]+Q.theta_read(y,H,mask,x)[0]))
    return out,v
def proj(nu,w):
    t,v=make_high(nu);basis=L.module(nu,w)
    U=[tword(word,t) for word,_ in basis]
    g=np.array([[sum(c*b.get(k,0) for k,c in a.items())%P for b in U] for a in U],dtype=np.int64)
    r,ci,_=rr(np.column_stack((g,np.eye(len(g),dtype=np.int64))),P);assert ci[:len(g)]==list(range(len(g)))
    A=[E.higher(fword(word,v)) for word,_ in basis]
    zeros={}
    for j,u in enumerate(U):
        for i,z in enumerate(A):
            co=int(r[i,len(g)+j])
            if not co:continue
            for m,f in z.items():addmap(zeros.setdefault(m,{}),co*f,u)
    return {m:d for m,d in zeros.items() if d}
def main():
    w=(3,0,-3);g=[(3,3,0),(4,2,2)];rows=[proj(nu,w) for nu in g]
    I=sorted(set().union(*(r.keys() for r in rows)))
    total={}
    for r in rows:
        for m,z in r.items():addmap(total.setdefault(m,{}),1,z)
    # Scalar chiral hooks separately have zero little U(1) charge on the four-span.
    def central(key):return sum((k&7).bit_count()-(k>>3).bit_count() for k in key)
    def classify(z):
        return sorted({(central(k[:2]),central(k[2:])) for r in z.values() for k in r})
    print('chiral pairs by charge',[(n,classify(r)) for n,r in zip(g,rows)],'sum',classify(total),flush=True)
    for m,r in total.items():
        a={k:c for k,c in r.items() if central(k[:2])==central(k[2:])==0}
        if a:
            print('balanced coefficient nonzero',m,a,flush=True);break
    # Comparisons above involve unprojected exterior testers. Some balanced terms can annihilate
    # the physical row symmetries. Evaluate genuine chiral polynomials with their Bose sums.
    fac=M.tables(3)
    es=[C.Eval((4,0,0),[[r.get(m,{})] for m in I],3,fac) for r in rows]
    import random
    rng=random.Random(73154);cnt=0
    for j in range(24):
        nodes=[]
        for h in range(2):
            p=rng.sample(range(7),7);b=rng.sample(range(7),3)
            nodes.extend([[2,5,p[:3],[(h,0,p[3])]],[3,2,b[:2],[(h,1,p[3])]]])
        c=[nodes,2,[sorted(rng.sample(range(7),2)) for _ in range(2)]]
        x,y=[e.evaluate(c).ravel() for e in es]
        print('trial',j,'nonzero pieces',np.count_nonzero(x),np.count_nonzero(y),'sum',np.count_nonzero((x+y)%P),flush=True)
        cnt+=int(np.any(x))
        if np.any((x+y)%P) or cnt>=4:break
if __name__=='__main__':main()

