"""An actual sixth-normal derivative of the all-state GX pair residue.
The hard sextic stays at archived frame 428. A genuine 6D split has opposite
normal momenta at the marked pair and keeps both input little frames analytic."""
from A0011_six_normal import Q,np,J,O,inv,E,vector,controls,W,digest
from A0011_quintic_covariant import T
from A0010_sew import drop
from itertools import combinations
from math import prod
from random import Random
from functools import cache
from pathlib import Path
from flint import fmpq_mat
import six_chirality_transform as CH
import json
M=T.M
class Dual:
    def __init__(self,a=0,b=0):self.a=Q(a);self.b=Q(b)
    def __add__(self,v):
        v=du(v);return Dual(self.a+v.a,self.b+v.b)
    __radd__=__add__
    def __neg__(self):return Dual(-self.a,-self.b)
    def __sub__(self,v):return self+-du(v)
    def __rsub__(self,v):return du(v)+-self
    def __mul__(self,v):
        v=du(v);return Dual(self.a*v.a,self.a*v.b+self.b*v.a)
    __rmul__=__mul__
    def __truediv__(self,v):
        v=du(v);return Dual(self.a/v.a,(self.b*v.a-self.a*v.b)/v.a**2)
    def __rtruediv__(self,v):return du(v)/self
    def __bool__(self):return bool(self.a or self.b)
    def __eq__(self,v):
        v=du(v);return self.a==v.a and self.b==v.b
def du(v):return v if isinstance(v,Dual) else Dual(v)
def det0(A):
    z=fmpq_mat([[str(q) for q in r] for r in A]).det();return Q(str(z))
def det(A):
    if not any(isinstance(x,Dual) for x in A.flat):return det0(A)
    a=np.vectorize(lambda q:du(q).a,otypes=[object])(A);v=np.vectorize(lambda q:du(q).b,otypes=[object])(A)
    out=0
    for j in range(len(a)):
        if any(v[:,j]):
            b=a.copy();b[:,j]=v[:,j];out+=det0(b)
    return Dual(det0(a),out)
def wdg(x,y):return np.outer(x,y)-np.outer(y,x)
def antis(x,y):
    p=wdg(x,y);o=np.zeros((4,4),object)
    for i,j in E:
        k,l=[a for a in range(4) if a not in (i,j)]
        o[i,j]=-(-1)**(i+j-1)*p[k,l];o[j,i]=-o[i,j]
    return o
def vol(a,b,c):
    X=np.array([a,b,c],object)
    return np.array([(-1)**(3+i)*det(X[:,[k for k in range(4) if k!=i]]) for i in range(4)],object)
@cache
def base():
    G=M.S.frame(428);L=G[:4];s,c=L[:,0],L[:,1]
    for w in ([2,-3,5,7],[3,-1,2,5]):
        a=np.array(list(map(Q,w)),object);q=s@O;i=next(i for i,v in enumerate(q) if v);a[i]-=(q@a)/q[i]
        if any(vol(s,a,c)):break
    cols=[vector(wdg(s,v)) for v in np.eye(4,dtype=int).astype(object)]+[vector(wdg(c,a))]
    A=fmpq_mat([[str(q) for q in r] for r in np.array(cols,object).T])
    bv=fmpq_mat([[str(v)] for v in vector(O)]);R,rank=fmpq_mat([r+s for r,s in zip(A.tolist(),bv.tolist())]).rref();assert rank==4
    coeff=[Q(0)]*5
    for row in R.tolist()[:rank]:
        k=next(k for k,v in enumerate(row[:-1]) if v);coeff[k]=Q(str(row[-1]))
    w=np.array(coeff[:4],object);u=coeff[4]
    assert np.array_equal(wdg(s,w)+u*wdg(c,a),O);return G,a,w,u
def split(tau):
    G,a,w,u=base();L=G[:4];s,c=L[:,0],L[:,1];b=c-a
    se=s+c*(tau*u);aa=a+w*tau;bb=c-aa
    old=O.T@s;idx=next(k for k,v in enumerate(old) if v)
    kap=vol(s,a,b)[idx]/old[idx];assert kap
    tt=vol(se,aa,bb)/kap
    def comp(x,h):
        z=antis(se,x)[idx]/tt[idx]+tt*(h[idx]/old[idx])
        assert np.array_equal(wdg(tt,z),antis(se,x));return z
    ta,tb=comp(aa,O.T@a),comp(bb,O.T@b)
    B=[np.column_stack((se,aa,se,bb,L[:,2:])),np.column_stack((tt,ta,tt,tb,(O.T@L)[:,2:]))]
    gp=np.array([[1,0],[tau*u,1]],object)
    S=O.T@L[:,:2];V=np.column_stack((tt,ta+tb))
    ix=next(z for z in E if det0(S[list(z)]));gm=inv(S[list(ix)])@V[list(ix)]
    assert det(gm)==1 and np.array_equal(S@gm,V)
    def rev(g):return np.array([[g[1,1],-g[0,1]],[-g[1,0],g[0,0]]],object)
    return G,B,[rev(gp),rev(gm)],kap
@cache
def body():
    file=M.P.root/'seven-actual-order3-pair-428.json';raw=json.loads(file.read_bytes())['sextic']
    return CH.convert({int(k):Q(v) for k,v in raw.items()},4),file
def project(tau,selectors,independent=False):
    G,B,rinv,kap=split(tau);J7=T.little(7);J6=T.little(6);body0,_=body();mats=[];raw=[];factor=Q(1)
    for k,ids in enumerate(selectors):
        chi=k//2;sel=np.array(ids,dtype=object) if np.ndim(ids)==2 else np.eye(14,dtype=int).astype(object)[list(ids)]
        lin=sel@J7@B[chi].T;h=sel[:,0]-sel[:,2];X=np.column_stack((sel[:,0],sel[:,1]+sel[:,3],sel[:,4:]))
        X[:,:2]=X[:,:2]@rinv[chi]
        cs=X@J6@G[4:].T@(-M.L.J)
        mat=np.column_stack((lin,h,cs));q=len(ids)-5
        mats.append({sum(1<<i for i in t):det(mat[:,[0,1,2,3,4,*[5+i for i in t]]]) for t in combinations(range(4),q)})
        if independent and isinstance(tau,Dual):
            ar=sel.copy();zz=lin.copy();f=Q(1)
            for n in range(4):
                h0=next(q for q in range(n,len(ar)) if du(zz[q,n]).a)
                if h0!=n:ar[[h0,n]]=ar[[n,h0]];zz[[h0,n]]=zz[[n,h0]];f=-f
                piv=zz[n,n];f*=piv
                for q in range(n+1,len(ar)):
                    v=zz[q,n]/piv;ar[q]=ar[q]-ar[n]*v;zz[q]=zz[q]-zz[n]*v
            small=ar[4:];dx=small[:,0]-small[:,2];h0=next(q for q,d in enumerate(dx) if du(d).a)
            f*=(-1)**h0*dx[h0];res=[]
            for q,w in enumerate(small):
                if q==h0:continue
                z=w-small[h0]*(dx[q]/dx[h0]);y=np.concatenate((np.array([z[0],z[1]+z[3]],object)@rinv[chi],z[4:]))
                assert not np.any(G[:4]@J6@y)
                res.append(y@J6@G[4:].T@(-M.L.J))
            raw.append({sum(1<<i for i in t):det(np.array(res,object)[:,t]) for t in combinations(range(4),len(res))});factor*=f
        elif independent:
            f,rows=drop(sel,lin,4);factor*=f;raw.append(rows)
    val=-kap**2*sum(v*prod(vals) for mask,v in body0.items() if all(vals:=[m.get((mask>>(4*i))&15,0) for i,m in enumerate(mats)]))
    if isinstance(tau,Dual) and independent:
        other=-kap**2*factor*sum(v*prod(vals) for mask,v in body0.items() if all(vals:=[m.get((mask>>(4*i))&15,0) for i,m in enumerate(raw)]))
        assert val==other
    elif independent and factor:
        gs=[inv(rinv[0])]*2+[inv(rinv[1])]*2
        assert val==factor*M.read([body0],raw,gs,G,kap)[0]
    return val
def main():
    controls();out=[]
    for n in (127,149):
        rng=Random(n);ids=[[[rng.randint(-3,3) for h in range(14)] for k in range(7)] for q in range(4)]
        z=project(Dual(0,1),ids,True)
        if not du(z).b:continue
        vals=[project(t,ids,True) for t in (Q(0),Q(1),Q(-1,3))]
        assert du(z).a==vals[0]
        # Reflecting just the infinitesimal normal reverses the signed derivative.
        assert du(project(Dual(0,-1),ids)).b==-du(z).b
        out.append(dict(ordinary_integer_tester_seed=n,base=str(du(z).a),normal_derivative=str(du(z).b),
                        finite_independent=list(map(str,vals))))
        if len(out)==2:break
    assert len(out)==2;file=body()[1]
    return dict(full_GX=out,cut='equal opposite unit sixth-normal momenta on a stationary frame-428 daughter',
                sha256={p.name:digest(p) for p in (Path(__file__),file,M.P.root/'six_chirality_transform.py',M.P.root/'seven_six_dimensional_pair_map.py')})
if __name__=='__main__':print(json.dumps(main(),indent=1))

