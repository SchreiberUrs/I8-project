"""All fifteen five-dimensional 3+5 pole numerators in potential coordinates.
A tester r_i is w_i^t L_i. The preimage w_i is an auxiliary coordinate. Its
individual-leg shift changes only contact terms in the sum of simple poles."""
from A0011_quintic_covariant import T,S,N,J,O,Q,np,controls,W,pair,fixture,prod,Random,combinations,polar
from A0011_soft_pencil import det4
from A0011_normal_sewing import det0
from replay_A0010 import digest
from functools import cache
from pathlib import Path
import json
ED=list(combinations(range(6),2))
def pf(P):return P[0,1]*P[2,3]-P[0,2]*P[1,3]+P[0,3]*P[1,2]
def mix(P,R):return pf(P+R)-pf(P)-pf(R)
def momenta(L):return [b@J@b.T for b in np.hsplit(L,6)]
def aug(p,b):
    out=np.zeros((5,5),object);out[:4,:4]=p;out[:4,4]=b;out[4,:4]=-b;return out
def cof(P,R):
    return np.array([(-1)**k*mix(np.delete(np.delete(P,k,axis=0),k,axis=1),np.delete(np.delete(R,k,axis=0),k,axis=1)) for k in range(5)],object)
def terms(ps,ws,cut,s,degree):
    i,j=cut;spec=[k for k in range(6) if k not in cut];p=[ps[k] for k in spec]+[ps[i]+ps[j]]
    M=np.array([[-mix(a,b) if i!=j else Q(0) for j,b in enumerate(p)] for i,a in enumerate(p)],object)
    edges=list(combinations(range(5),2));ss=sum(M[a,b]**2 for a,b in edges)
    if degree==1:
        det=det4(M[:4,:4]);mid=0
        for a,b in edges:
            x,y,z=[k for k in range(5) if k not in (a,b)]
            mid+=M[a,b]**3*M[x,y]*M[y,z]*M[z,x]
        trace=prod((r[0][i]-r[0][j])@s for r in ws)
        # Literal signed cubic times the physical bottom of five(), including 1/4.
        return [2*ss*det*trace,Q(2,3)*mid*trace]
    assert degree==2
    us=[];bs=[];au=[];nn=[]
    for a,b in ws:
        x=(a[i]-a[j])@s;y=(b[i]-b[j])@s
        us.append([x*b[k]-y*a[k] for k in spec])
        v=[ps[k]@w for k,w in zip(spec,us[-1])];v.append(-sum(v));bs.append(v)
        U=[aug(P,q) for P,q in zip(p,v)];au.append(U);nn.append({e:cof(U[e[0]],U[e[1]]) for e in edges})
    def mixed(k,f,g):
        m=au[f][k].copy();m[:4,4]=bs[g][k]
        if k<4:m[4,4]=us[f][k]@p[k]@us[g][k]
        return m
    Y=np.array([[nn[f][0,1]@mixed(3,f,g)@nn[g][0,2] for g in range(4)] for f in range(4)],object)
    gs=6*ss*polar(Y);e=0
    for i0,j0 in edges:
        a,b,c=[k for k in range(5) if k not in (i0,j0)]
        X=np.array([[nn[f][i0,j0]@au[f][a][:,:4]@O@au[g][b][:4,:]@nn[g][i0,j0] for g in range(4)] for f in range(4)],object)
        e+=M[i0,j0]*polar(X)
    return [-gs,-e]
def decomp(Z):
    Z=Z.copy();out=[]
    while np.any(Z):
        e=next((q for q in np.eye(4,dtype=int).astype(object) if q@Z@q),None)
        if e is None:
            i,j=next((i,j) for i,j in combinations(range(4),2) if Z[i,j]);e=np.eye(4,dtype=int)[i]+np.eye(4,dtype=int)[j]
        v=Z@e;c=1/(e@v);out.append((c,v));Z=Z-c*np.outer(v,v)
    return out
def numerator(ps,ws,cut,degree):
    if degree==3:
        def down(rr):
            a,b,c=rr
            def dot(u,v):return sum(x@p@y for x,p,y in zip(u,ps,v))
            return [[dot(a,b)*z-dot(a,c)*y+dot(b,c)*x for x,y,z in zip(a,b,c)]]
        return numerator(ps,[down(r) for r in ws],cut,1)
    i,j=cut;H=ps[i]@O@ps[j]
    Z=-(H+H.T)/2;parts=decomp(Z)
    fun=lambda s:np.array(terms(ps,ws,cut,s,degree),object)
    vals=[fun(v) for c,v in parts];out=sum((c*c*z for (c,v),z in zip(parts,vals)),np.array([Q(0),Q(0)],object))
    for a,b in combinations(range(len(parts)),2):
        c,v=parts[a];d,w=parts[b]
        out+=c*d*(fun(v+w)+fun(v-w)-2*vals[a]-2*vals[b])/6
    return out.tolist()
def potentials(P,rows,seed=0):
    rng=Random(seed);ww=[]
    for rr in rows:
        group=[]
        for r in rr:
            leg=[]
            for k,B in enumerate(np.hsplit(P,6)):
                ix=next(ix for ix in combinations(range(4),2) if det0(B[list(ix)]))
                w=np.array([Q(rng.randint(-3,3)) for _ in range(4)],object);w[list(ix)]=0
                w[list(ix)]=N.inv(B[list(ix)].T)@(r[2*k:2*k+2]-B.T@w);assert np.array_equal(B.T@w,r[2*k:2*k+2]);leg.append(w)
            group.append(leg)
        ww.append(group)
    return ww
def main():
    controls();out=[]
    for sec in (132,137,142):
        P=fixture(sec);p=momenta(P);ker=S.P.kernel(P@T.little(6));gen=Random(sec)
        for degree in (1,2,3):
            rows=[[np.array([gen.randint(-3,3) for _ in ker],object)@ker for _ in range(degree)] for f in range(4)]
            true=pair(P,rows);vals=[numerator(p,potentials(P,rows,q),(0,1),degree) for q in (13,17)]
            assert vals==[true,true],(sec,degree,vals,true)
            assert np.array_equal(p[0]@O@p[1],(p[0]@O@p[1]).T)
            out.append(dict(seed=sec,sector=degree,numerator=list(map(str,true))))
    return dict(signed_pair_tests=out,inputs={p.name:digest(p) for p in (Path(__file__),W/'A0011_quintic_covariant.py',W/'A0011-quintic-covariant.json')})
if __name__=='__main__':print(json.dumps(main(),indent=1))
