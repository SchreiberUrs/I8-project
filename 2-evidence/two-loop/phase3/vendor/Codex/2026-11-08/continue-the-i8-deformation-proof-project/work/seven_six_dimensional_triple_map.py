"""Six-dimensional 3|4 all-state cut including all classical, R4 and D-seed placements."""
from itertools import combinations
from math import prod
import random,json
import numpy as np
import seven_six_dimensional_pair_map as M
W=M.W;S=M.S;P=M.P;Q=M.Q;L=M.L;F=L.F
m=L.W.m;c4=L.W.c4
J2=P.frames.K.J2.astype(object)
def little(n):return np.kron(np.eye(n,dtype=int),J2)
def four(l,t):
    Z=np.zeros((4,len(l)*2),dtype=object);Z[:2,::2]=np.array(l,dtype=object).T;Z[2:,1::2]=np.array(t,dtype=object).T
    return Z
def block(Z,i):return Z[:,2*i:2*i+2]
def antis(Z):
    vs=[]
    for i in range(Z.shape[1]//2):
        A=M.anti(*block(Z,i).T);k=next(j for j in range(4) if any(A[j]))
        v=A[k];vs.append(np.column_stack((v,M.comp(v,A))))
    return np.column_stack(vs)
def fixture():
    l,t=m.frame(5,132);Lr=four(l,t);Or=P.O0[:4,:4].T
    rng=random.Random(1441);ll,tt=m.frame(4,731);La=four(ll,tt);idx=P.rref(La)[1];assert idx[:2]==[0,1]
    s,c=block(Lr,0).T;dst=np.column_stack((s,-c,[Q(rng.randint(-5,5)) for i in range(4)],[Q(rng.randint(-5,5)) for i in range(4)]))
    X=dst@P.reverse(La[:,idx]);left=(X@La)[:,2:];L0=np.column_stack((left,Lr[:,2:]))
    T0=np.column_stack((antis(left),(Or@Lr)[:,2:]));glob=little(7);J5=little(5)
    assert not np.any(L0@glob@L0.T) and not np.any(T0@glob@T0.T)
    mats=[]
    for Z in (L0,T0):
        mats.append([[block(Z,i)[a,0]*block(Z,i)[b,1]-block(Z,i)[a,1]*block(Z,i)[b,0] for a,b in combinations(range(4),2)] for i in range(7)])
    assert all(len(P.rref(T)[1])==6 for T in mats)
    rv=c4.residual_vector(l,t);u=next(w for w in c4.dual(l,t) if c4.dot(rv,w));u=m.scale(u,1/c4.dot(rv,u))
    R=np.zeros((2,10),dtype=object);R[0,::2]=rv;R[1,1::2]=u
    assert np.array_equal(R@J5@R.T,J2)
    return L0,T0,Lr,Or@Lr,R,l,t
def fuseslot(rows,B,LR,R,gg):
    rows=np.array(rows,dtype=object);n=len(rows)
    src=B[:,:6]
    def volume(u,v):return S.N.det(np.vstack((src,u[:6],v[:6])))
    hs={(i,j):volume(rows[i],rows[j]) for i,j in combinations(range(n),2)}
    piv=next((e for e,v in hs.items() if v),None)
    if piv is None:return 0,[]
    i,j=piv;h=hs[piv];keeps=[k for k in range(n) if k not in piv];U=[]
    for k in keeps:
        z=rows[k]-rows[i]*(volume(rows[k],rows[j])/h)-rows[j]*(volume(rows[i],rows[k])/h)
        Bp=block(LR,0)@gg
        p=M.coords(Bp,src@little(3)@z[:6])
        # Bp J row^t = p_left. Re-express the fused label in the original LR basis.
        w=np.concatenate(((-J2@p).T@P.reverse(gg),z[6:]))
        assert not any(LR@little(5)@w)
        cs=w@little(5)@R.T@(-J2);assert len(P.rref(np.vstack((R[0]*cs[0]+R[1]*cs[1]-w,LR)))[1])==4
        U.append(cs)
    return L.W.H.parity(piv+tuple(keeps))*h,U
def fivebody(l,t,rhos):
    k=len(rhos[0]);assert all(len(u)==k for u in rhos)
    # The local masks for one spinor pair have degree at most two. Use pairs of rationals for Gaussian factors.
    def gm(x,y):return (x[0]*y[0]-x[1]*y[1],x[0]*y[1]+x[1]*y[0])
    def plus(z,i,a,b):
        x,y=z.get(i,(0,0));z[i]=(x+a,y+b)
        if z[i]==(0,0):del z[i]
    read={0:(Q(1),Q(0))}
    for (i,j,sg),vs in zip(F.pairs,rhos):
        out={1<<i:(1,0),1<<j:(0,sg)}
        for a,b in vs:
            zz={}
            for k0,c in out.items():
                for bit,sp in ((i,(1,0)),(j,(0,-sg))):
                    sign=(-1)**((k0% (1<<bit)).bit_count());fac=a if k0>>bit&1 else b
                    y=gm(c,sp);plus(zz,k0^(1<<bit),sign*fac*y[0]/2,sign*fac*y[1]/2)
            out=zz
        zz={}
        for x,u in read.items():
            for y,v in out.items():
                assert not x&y
                sign=(-1)**sum((x>>(j+1)).bit_count() for j in range(8) if y>>j&1)
                w=gm(u,v);plus(zz,x|y,sign*w[0],sign*w[1])
        read=zz
    p3=m.af.data(l,t)[2];vals=[]
    for o in range(3):
        mu=[0,Q(-1,3),-p3/9][o]
        pol={0:m.f5(l,t,o),255:-m.f5(t,l,o),**{i:v*mu for i,v in L.W.B.phi.items()}}
        z=[sum(v*read.get(i,(0,0))[j] for i,v in pol.items()) for j in (0,1)]
        assert not z[1];vals.append(z[0])
    return vals
def pi(B):
    L=B[:,:6]
    def mass(i,j):return S.N.det(np.column_stack((block(L,i),block(L,j))))
    return prod(mass(i,j) for i,j in combinations(range(3),2))
def read(rows,Fx,gs):
    p,m0,l,t,R,ls,ts=Fx
    A=[fuseslot(row,B,Z,R,g) for row,B,Z,g in zip(rows,[p,p,m0,m0],[l,l,t,t],gs)]
    h=-prod(v for v,w in A)
    if not h:return [0,0]
    cl,r4,D=fivebody(ls,ts,[w for v,w in A]);piL=pi(p);assert piL
    return [h*(D/piL+piL*cl),h*r4]
def main():
    import random
    rng=random.Random(1314);Fx=fixture();p,m0,*_=Fx
    gs=[np.eye(2,dtype=object)]*4
    new=[np.array([[2,1],[1,1]],dtype=object)]*2+[np.array([[1,-2],[1,-1]],dtype=object)]*2
    rec=[]
    for n in (2,3,4):
        r=[M.tests(B,rng,n) for B in (p,p,m0,m0)];co=read(r,Fx,gs)
        assert co==read(r,Fx,new) and all(co)
        for i,B in enumerate((p,p,m0,m0)):
            for k in range(n):r[i][k]+=B[k]*Q(3,2)
        assert co==read(r,Fx,gs);rec.append(dict(residual_degree=4*n,values=list(map(str,co))))
    print('genuine rank-six triple-cut coefficients',[(r['residual_degree'],len(r['values'])) for r in rec],flush=True)
    (P.root/'seven-six-dimensional-triple-map.json').write_text(json.dumps(dict(rows=rec,four_wave_pi=str(pi(p)),relative_pair_normalization=1,triple_normalization=-1),indent=2))
if __name__=='__main__':main()
