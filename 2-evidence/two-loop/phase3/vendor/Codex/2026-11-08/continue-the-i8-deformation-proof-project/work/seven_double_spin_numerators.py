"""Closed all-state double numerators on the six-plane, with only reference-vector charts."""
from itertools import combinations
from math import prod
import json,random
import numpy as np
import seven_double_triples as D
N=D.N;T=D.T;M=T.M;P=T.P;Q=T.Q;J=T.J2

def pp(Z,i):
    L=T.block(Z,i)
    return L@J@L.T

def ref(seed):
    rng=random.Random(seed);A=np.zeros((4,4),dtype=object)
    for i,j in combinations(range(4),2):
        A[i,j]=Q(rng.randint(-9,9));A[j,i]=-A[i,j]
    return A

def mat(p,m,i,j,A,r):
    # A is the anti-bivector of the momentum on the adjacent cubic branch.
    l=T.block(p,i);t=T.block(m,j)
    den=t[:,0]@r@t[:,1];assert den
    return J@l.T@A@r@t@J.T/den

def cross(p,m,i,j):
    return J@T.block(p,i).T@T.block(m,j)@J.T

def minors(Z,rows,i):
    X=np.vstack((Z,rows))
    return np.array([M.S.N.det(X[:,[0,1,2,3,4,5,2*i+j]]) for j in (0,1)],dtype=object)

def coeff(p,m,rows,typ,r):
    ci=(6,) if typ=='middle' else (3,4)
    if typ=='middle':
        aa=sum((pp(m,k) for k in range(3)),0*pp(m,0));ks={(6,6):mat(p,m,6,6,aa,r)}
    else:
        i,j=ci
        ks={(i,i):mat(p,m,i,i,pp(m,j),r),(j,j):-mat(p,m,j,j,pp(m,i),r),
            (i,j):-cross(p,m,i,j),(j,i):cross(p,m,j,i)}
    out=Q(1)
    for w,v in zip(rows[:2],rows[2:]):
        a={i:minors(p,w,i) for i in ci};b={i:minors(m,v,i) for i in ci}
        out*=sum((1 if i==j else -1)*(a[i]@K@b[j]) for (i,j),K in ks.items())
    return out,ks

def fixture():
    l,t=T.m.frame(4,731);L=T.four(l,t);m=P.O0[:4,:4].T@L
    p0,m0,g,a,kap=N.split_leg(L,m,np.array(list(map(Q,[2,5,-3,4]))),np.eye(2,dtype=object),(Q(5,3),Q(3,7)))
    left=D.leaf(*T.block(p0,2).T,924,random.Random(831))
    p=np.column_stack((left,p0[:,:4],p0[:,6:]));m=np.column_stack((T.antis(left),m0[:,:4],m0[:,6:]))
    assert all(N.rank(B)==6 and not np.any(B@T.little(7)@B.T) for B in (p,m))
    return p,m,kap

def leaf_read(z,B):
    h=[r[6]-r[8] for r in z]
    def tt(i,j):return M.S.N.det(np.vstack((B[:,:6],z[i][:6],z[j][:6])))
    return tt(0,1)*h[2]-tt(0,2)*h[1]+tt(1,2)*h[0]

def mass(p,indices):
    q=sum((pp(p,i) for i in indices),0*pp(p,0))
    return q[0,1]*q[2,3]-q[0,2]*q[1,3]+q[0,3]*q[1,2]

def run():
    rng=random.Random(6317);out=[]
    for typ in ('middle','leaf','off'):
        if typ=='leaf':p,m,kap=fixture()
        elif typ=='middle':p,m,cp,cm=D.fixture();kap=Q(1)
        else:p,m,*_=T.fixture()
        for i in range(3):
            rows=[M.tests(z,rng,3) for z in (p,p,m,m)]
            mode='leaf' if typ=='off' else typ
            val,ks=coeff(p,m,rows,mode,ref(812))
            assert val
            if typ!='off':
                goal=np.array([[kap,0],[0,0]],dtype=object)
                assert all(np.array_equal(K,goal) for K in ks.values())
                val2,_=coeff(p,m,rows,mode,ref(717));assert val2==val
                if typ=='leaf':
                    exp=kap**2*prod(leaf_read(z,B) for z,B in zip(rows,(p,p,m,m)))
                    pi2=mass(p,[5,6])*mass(p,[0,1,2,5])*mass(p,[0,1,2,6])
                else:
                    exp=kap**2*prod(D.cofactor(z,B,slice(0,6),C[0]) for z,B,C in zip(rows,(p,p,m,m),(cp,cp,cm,cm)))
                    pi2=prod(mass(p,t) for t in combinations((3,4,5),2))
                assert exp==val
                pi1=T.pi(p);assert pi1 and pi2 and pi1+pi2
                out.append(dict(type=typ,test=i,value=str(2*(pi1+pi2)*val),quartics=list(map(str,(pi1,pi2)))))
            for n,B in enumerate((p,p,m,m)):
                for j in range(3):rows[n][j]+=B[(n+j)%4]*Q(2,7)
            assert coeff(p,m,rows,mode,ref(812))[0]==val
    (P.root/'seven-double-spin-numerators.json').write_text(json.dumps(out,indent=1))
    print('separate double-sewing checks',len(out),'off-cut Ward shifts passed',flush=True)

if __name__=='__main__':run()
