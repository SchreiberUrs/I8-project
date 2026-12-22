"""Independent component checks on the retained classical action chart."""
from itertools import combinations
from fractions import Fraction as Q
from random import Random
import json
from component_laws import *
def vec(*entries):
    v=[0]*11
    for a,x in entries:v[a]=x
    return v
def fixture(eps_momentum):
    ps=[vec((0,1),(3,-1)),vec((1,2),(6,1)),vec((2,-1),(7,2)),vec((4,1),(8,-2)),eps_momentum]
    W=Waves(ps,(2,3,4));h={(1,4):unit(1),(3,7):unit(1,-2)}
    C={ (1<<0)|(1<<5)|(1<<8):unit(2,3),(1<<2)|(1<<4)|(1<<7):unit(2)}
    psi=total(((mu,j),unit(1<<label,num)) for label,start,mu in [(2,0,1),(2,4,5),(3,1,8),(3,3,2)]
              for j in range(start,32,7) for num in [(-1)**(j+label)*(j%3+1)])
    eps={j:unit(16,(-1)**j*(j%3+1)) for j in range(0,32,3)}
    return W,h,C,psi,eps
def variation(eps_momentum):
    W,h,C,psi,eps=fixture(eps_momentum)
    dh,dc,dp=supersymmetry(W,h,C,psi,eps)
    a=hatted(W,h,C,psi);b=hatted(W,merge(h,dh),merge(C,dc),merge(psi,dp))
    def diff(X,Y):return merge(Y,{k:scale(v,-1) for k,v in X.items()})
    return diff(a[2],b[2]),diff(a[3],b[3]),dh,dc,dp
def check():
    ind=0
    for a in range(11):
        for b in range(11):
            A=matrix((a,));B=matrix((b,))
            for i in range(32):
                vals=[]
                for M,N in ((A,B),(B,A)):
                    j,x,v=N[i];k,y,w=M[j];vals.append((k,(v+w)%2,x*y*(-1)**((v+w)//2)))
                assert vals[0][:2]==vals[1][:2]
                assert sum(v[2] for v in vals)==(2*ETA[a] if a==b else 0)
                ind+=1
    for i in range(32):assert matrix(tuple(range(10)))[i]==matrix((10,))[i]
    z=vec();a,b,h,c,p=variation(z);aa,bb,hh,cc,pp=variation(vec((0,5),(3,-3),(9,1)))
    assert a==aa and b==bb and h==hh and c==cc
    assert a and b and h and c and pp!=p
    # Cartan equation in the actually returned torsion-free tangent connection.
    W,frame,_,_,_=fixture(z);e,iv,_=frame_data(W,frame);o=lc(W,e,iv)
    for a0 in range(11):
        one={1<<mu:v for (mu,k),v in e.items() if k==a0}
        dec=convert_form(W,iv,d(W,one))
        for j,k in pairs:
            def om(x,i,y):return scale(o.get((x,min(i,y),max(i,y)),{}),ETA[i]*(1 if i<y else -1)) if i!=y else {}
            assert not add(dec.get((1<<j)|(1<<k),{}),om(j,a0,k),scale(om(k,a0,j),-1))
    # Test all 32 column spinors, all 352 RS output components at a non-null momentum.
    k0=vec((0,2),(1,1),(3,1),(5,-2))
    W=Waves([k0],(0,))
    for j in range(32):
        exact={(mu,j):unit(1,k) for mu,k in enumerate(k0) if k}
        assert not rs(W,{},{},exact)
    return dict(clifford_basis_identities=ind,orientation=1,rs_gauge_basis=32,
                rs_tested_components=32*352,hat_omega_changed_components=len(a),
                hat_F_changed_components=len(b),parameter_derivative_residuals=0,
                frame_law=len(h),potential_law=len(c),gravitino_law=len(pp))
if __name__=='__main__':print(json.dumps(check()))
