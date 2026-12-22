"""Exact all-column projection after stripping common monomials from the four detector jets."""
from B6_exact_pull import J,X,probe,wordminors,pull,cut,FLAGS,XI,np,fmpq
from B6_exact_six import evaluate as state
import B6_exact_six as S
from B6_gx_contact import gxmodel
from functools import cache
from math import lcm
@cache
def setup():
    h=S.columns();sol,_=S.V.V.inputs();allc=h+[list(sol)]
    ids=sorted(set(S.model()[1])|set(gxmodel()[1]))
    S.columns=lambda:allc;S.model=lambda:(None,ids);S.exactmodel.cache_clear()
    return len(allc)
def evaluate(j,i,th,fi,direct,row=0):
    nc=setup();prev=cut.F;cut.F=J
    try:L,R,rf,pre,s=cut.frame(j,i,4,th,XI,FLAGS[fi],direct)
    finally:cut.F=prev
    oldcoords=J.coords;shape=J.shape_;ii={k:i for i,k in enumerate(oldcoords)};adj=[]
    for r in (row,):
        for sp,n in ((3,'psi'),(4,'lowgrav' if j==3 else 'grav')):
            ws=[None]*3;ds=[1]*3;k=(sp-2,*shape[1:])
            for b in range(5):
                got=probe(r,n+str(j-3),b)
                if got is None:continue
                words,pp,c,d=got;z,dw,f=wordminors(j,i,rf,s,words,b)
                if not np.any(z):continue
                pu=pull(z,pp,c);g=min(b,4-b)
                pre0=J.const(pre)*J.const(f)**4
                coeff,dc=X.pack(np.array([pre0],dtype=object));t=X.mul(pu,coeff)
                den=4*d*dw**4*dc
                if ws[g] is None:ws[g]=t;ds[g]=den
                else:
                    joint=lcm(ds[g],den);ws[g]=ws[g]*(joint//ds[g])+t*(joint//den);ds[g]=joint
            nonzero=np.zeros(J.N,bool)
            for w in ws:
                if w is not None:nonzero|=np.any(w!=0,axis=1)
            supp=[c for c,v in zip(oldcoords,nonzero) if v and all(x<=y for x,y in zip(c,k))]
            lo=tuple(map(min,zip(*supp))) if supp else k
            cap=tuple(y-x for x,y in zip(lo,k));adj.append((lo,cap,ws,ds,bool(supp)))
    out=np.array([[fmpq(0) for _ in range(nc)] for t in adj],dtype=object)
    if not any(q[-1] for q in adj):return out.reshape(1,2,nc).tolist()
    newshape=tuple(map(max,zip(*(t[1] for t in adj))));J.setring(newshape)
    geo=[ii[k] for k in J.coords]
    def cutframe(A):
        return np.array([J.Q(tuple(v.v[n] for n in geo)) if isinstance(v,J.Q) else v for v in A.flat],dtype=object).reshape(A.shape)
    from B6_Q_project import project
    from B6_Q_volumes import features
    S.features=features;tests=[]
    for lo,cap,ws,ds,supp in adj:
        block=[]
        for v in ws:
            if v is None or not supp:block.append(None);continue
            y=np.zeros((J.N,v.shape[1]),dtype=object)
            for k,e in enumerate(J.coords):
                if all(x<=h for x,h in zip(e,cap)):
                    y[k]=v[ii[tuple(x+b for x,b in zip(e,lo))]]
            block.append(y)
        tests.append((cap,block,ds))
    return project(cutframe(L),cutframe(R),tests).reshape(1,2,nc).tolist()

