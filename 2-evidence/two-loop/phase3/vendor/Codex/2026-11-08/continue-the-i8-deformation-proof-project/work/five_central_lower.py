"""Exact Sp4 trace equations for the regular part of the central five-plane six-wave body."""
from fractions import Fraction as Q
from itertools import combinations,permutations
from functools import cache
from collections import Counter
import json,numpy as np
import five_fourier_read as F
import five_pencil_divisor as G
import five_chain_basis as C
W=F.W;P=F.P
pairs=list(combinations(range(4),2))
J=np.block([[np.zeros((2,2),dtype=int),np.eye(2,dtype=int)],[-np.eye(2,dtype=int),np.zeros((2,2),dtype=int)]])
tau={(i,):int(J[a,b]) for i,(a,b) in enumerate(pairs) if J[a,b]}
def add(a,k,z):
    if z:
        a[k]=a.get(k,0)+z
        if not a[k]:del a[k]
def mult(a,b):
    c={}
    for k,x in a.items():
        for l,y in b.items():add(c,tuple(sorted(k+l)),x*y)
    return c
def scale(a,x):return {k:v*x for k,v in a.items() if x*v}
def summ(parts):
    c={}
    for v in parts:
        for k,x in v.items():add(c,k,x)
    return c
def reduce(f):
    out={}
    for k,x in f.items():
        if 0 in k and 5 in k:
            l=list(k);l.remove(0);l.remove(5);l=tuple(l)
            for a,b,s in [(1,4,1),(2,3,-1)]:
                add(out,tuple(sorted(l+(a,b))),s*x)
        else:add(out,k,x)
    return reduce(out) if any(0 in k and 5 in k for k in out) else out
def read(f,z):return sum(v*np.prod([z[i] for i in k],dtype=object) for k,v in f.items())
@cache
def maskpoly(mask):
    parts=[];seq=[];den=2**8
    for i,j,sg in F.pairs:
        w={i:1,j:1j*sg};b={i:1,j:-1j*sg}
        hit=tuple(k for k in [i,j,8+i,8+j] if mask>>k&1);hit=tuple(sorted(hit))
        h=sum(1<<k for k in hit);seq.extend(hit)
        z=W.B.wedge({1<<k:v for k,v in w.items()},{1<<(8+k):v for k,v in w.items()})
        co={}
        for kk,(a,bb) in enumerate(pairs):
            v=z
            for ix in (a,bb):
                if ix<2:v=F.ins(F.slot([ix==0,ix==1],b),v)
                else:v=W.B.wedge({1<<k:t for k,t in F.slot([ix==2,ix==3],b).items()},v)
            if v.get(h):co[(kk,)]=v[h]
        if not co:return {}
        parts.append(co)
    sg=W.H.parity(seq)
    co={():sg}
    for f in parts:co=mult(co,f)
    return {k:(int(v.real),int(v.imag)) for k,v in co.items()}
def bodypoly(pol):
    im={};re={}
    for mask,c in pol.items():
        for k,(x,y) in maskpoly(mask).items():
            add(re,k,x*c);add(im,k,y*c)
    assert not reduce(im)
    return scale(reduce(re),Q(1,256))
# Mixed second derivative D = J_ab d/du_a d/dv_b, with D(tau)=4.
@cache
def pair_der(k,h):
    i,j=pairs[k];a,b=pairs[h]
    sk=np.zeros((4,4),dtype=int);sh=sk.copy();sk[i,j]=sh[a,b]=1;sk[j,i]=sh[b,a]=-1
    # Grad_u chi = sk v ; Grad_v chi = -sk u. Evaluate on e_r,e_s to read its chi_rs coefficient.
    cross=-(sk.T@J@sh+sh.T@J@sk).T
    return {(n,):int(cross[r,s]) for n,(r,s) in enumerate(pairs) if cross[r,s]}
def D(f):
    out={}
    for word,v in f.items():
        for j,k in enumerate(word):
            add(out,word[:j]+word[j+1:],2*int(J[pairs[k]])*v)
            for h in range(j):
                for (n,),c in pair_der(k,word[h]).items():
                    add(out,tuple(sorted(word[:h]+word[h+1:j]+word[j+1:]+(n,))),v*c)
    return reduce(out)
def primitive_linear(f):
    z=D(f).get((),0)
    return summ([f,scale(tau,-Q(z,4))])
def invariant_data(Zbas):
    # Zbas has four physical spin rows, then four canonical symplectic detector rows.
    L=Zbas[:4];O=np.zeros((6,6),dtype=object);O[:4,:4]=P.O0[:4,:4]
    rowsT=[];rowsC=[];mass=None
    for a,b in pairs:
        Z=np.vstack((L,Zbas[[4+a,4+b]]))
        B=np.array([np.outer(Z[:,2*i],Z[:,2*i+1])-np.outer(Z[:,2*i+1],Z[:,2*i]) for i in range(6)],dtype=object)
        bs=B[:,C.u6[0],C.u6[1]]
        H=(bs@np.array(C.hp.reshape(15,-1),dtype=object)).reshape(6,15,15)
        vh=(bs@H)
        V=B[:,None]@O@B[None,:]
        V=(V+V.swapaxes(0,1))[:,:,C.u6[0],C.u6[1]].reshape(36,15)
        rowsT.append((vh@bs.T).reshape(-1));rowsC.append((vh@V.T).reshape(-1))
        if mass is None:
            X=Z[:4].T@O[:4,:4]@Z[:4]
            mass=np.array([G.P.coefficients(lambda t:0)[0] for _ in range(36)],dtype=object)
            for i,j in P.edges:
                h=X[np.ix_([2*i,2*i+1],[2*j,2*j+1])];mass[6*i+j]=mass[6*j+i]=h[0,1]*h[1,0]-h[0,0]*h[1,1]
    return np.array(rowsT).T,np.array(rowsC).T,mass
def lower(Z):
    T,Cv,M=invariant_data(Z)
    s3=sum(M[6*i+j]**3 for i,j in P.edges)
    tr=sum(M[6*i+j]*M[6*i+k]*M[6*j+k] for i,j,k in combinations(range(6),3))
    t2=mult(tau,tau);t4=mult(t2,t2)
    ct=[scale(t4,s3),scale(t4,tr)]
    tabs=json.loads((P.root/'five-central-lower-candidates.json').read_text())
    cache0={}
    def lin(k,i):
        if (k,i) not in cache0:
            vs=(T if k=='T' else Cv)[i]
            cache0[k,i]=primitive_linear({(n,):a for n,a in enumerate(vs) if a})
        return cache0[k,i]
    for tab in tabs:
        c={}
        for perm in permutations(range(6)):
            sc=1;fs=[]
            for kind,pat in tab:
                j=0
                for i in pat:j=j*6+perm[i]
                if kind=='s':sc*=M[j]
                else:fs.append(lin(kind,j))
            for k,v in mult(*fs).items():add(c,k,sc*v)
        ct.append(reduce(mult(c,t2)))
    return ct
def bas(l,t,frm):
    return F.matrix(l,t,frm,[((1,0),(0,0)),((0,1),(0,0)),((0,0),(1,0)),((0,0),(0,1))])
def main():
    rec=[];rows=[];con=[]
    one={():1}
    assert D(tau)=={():4} and D(mult(tau,tau))==scale(tau,10)
    for seed in (137,142,139,135):
        try:l,t=W.m.frame(6,seed);p,x,frm=W.body(l,t)
        except (ValueError,ZeroDivisionError):continue
        P0=bodypoly(p);X0=bodypoly(x)
        tests=[((1,2),(2,1)),((2,1),(-3,4))]
        zz=np.array([list(pc)+list(qc) for pc,qc in tests],dtype=object);v=[zz[0,a]*zz[1,b]-zz[0,b]*zz[1,a] for a,b in pairs]
        assert read(P0,v)==F.ev(p,F.readforms(tests),2)[0] and read(X0,v)==F.ev(x,F.readforms(tests),2)[0]
        A=[D(h) for h in lower(bas(l,t,frm))];y=D(P0);z=D(X0)
        print('trace of exchange zero',not z,flush=True)
        ids=sorted(set(y)|set(z)|set().union(*A));M=[[s.get(i,0) for s in [*A,y,z]] for i in ids]
        rows+=M;_,col=P.rref(rows);print('seed',seed,'shape',len(rows),col,flush=True)
        rec.append(dict(seed=seed,eqs=len(M),independent_columns=col))
        if len(rec)>=3:break
    mat=np.array(rows,dtype=object)
    A=mat[:,:4];_,ix=P.rref(A.T)
    if len(ix)!=4:raise ValueError('incomplete scalar and quadratic tests')
    sol=P.reverse(A[ix])@mat[ix,4:];rem=A@sol-mat[:,4:]
    print('sol',sol,'remaining',np.count_nonzero(rem,axis=0),flush=True)
    assert not np.any(rem)
    out=dict(frames=rec,selected_rows=ix,coefficients=[[str(v) for v in line] for line in sol],equations=len(mat))
    (P.root/'five-central-lower-solution.json').write_text(json.dumps(out,indent=2))
if __name__=='__main__':main()
