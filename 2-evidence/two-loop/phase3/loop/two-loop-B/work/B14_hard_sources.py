"""Massive KK determinant at weight ten, with two external antifields and two gauge ghosts."""
from fractions import Fraction as Q
from math import comb, factorial, prod
from itertools import combinations
import numpy as np


def edge(b,a,i,j):
    return (int(b[i])-int(b[j]))*(int(a[i])-int(a[j]))


def contracted(b1,a1,b2,a2):
    # The two source Hessians each give 2/3 and each off-diagonal propagator gives 1/2.
    return Q(sum(edge(b1,a1,i,j)*edge(b2,a2,i,j) for i,j in combinations(range(len(a1)),2)),9)


def independent_tensor(b1,a1,b2,a2):
    d=len(a1)
    signature=[-1]+[1]*(d-1)
    basis=[]
    for i in range(d):
        for j in range(i,d):
            e=np.zeros((d,d),dtype=np.int64)
            e[i,j]=e[j,i]=1
            basis.append((i,j,e))
    action=[]
    for b,a in ((b1,a1),(b2,a2)):
        A,B=np.diag(a),np.diag(b)
        hess=np.zeros((len(basis),len(basis)),dtype=object)
        for v,(i,j,H) in enumerate(basis):
            H=np.asarray(signature)[:,None]*H
            for w,(k,l,K) in enumerate(basis):
                K=np.asarray(signature)[:,None]*K
                KA,HA=K@A-A@K,H@A-A@H
                hess[v,w]=Q(int(np.trace(B@(H@KA-KA@H+K@HA-HA@K))),6)
        action.append(hess)
    def eta(i,j):
        return signature[i] if i==j else 0
    P=np.asarray([[Q(eta(i,k)*eta(j,l)+eta(i,l)*eta(j,k),2)-Q(eta(i,j)*eta(k,l),d-2)
                    for k,l,_ in basis] for i,j,_ in basis],dtype=object)
    # Contract only the occupied rows after constructing the entire gauged numerator.
    sparse=[[(i,j,v) for (i,j),v in np.ndenumerate(h) if v] for h in action]
    return sum(u*v*P[j,k]*P[l,i] for i,j,u in sparse[0] for k,l,v in sparse[1])


def certificate():
    I=np.eye(11,dtype=np.int64)
    a,b=I[1],I[2]
    direct=contracted(a,a,b,b)
    crossed=contracted(a,b,b,a)
    assert direct==crossed==Q(1,9)
    assert contracted(a,a,a,a)==Q(10,9)
    assert independent_tensor(a,a,b,b)==direct
    assert independent_tensor(a,b,b,a)==crossed
    param=Q(factorial(4),factorial(9))
    angular=[]
    for r in range(5):
        sphere=prod(range(1,2*r,2))
        angular.append(Q((-1)**(4+r)*comb(4+r,2*r)*2**r*sphere,factorial(5+r)))
    assert param==sum(angular)==Q(1,15120)
    # Incoming ghost momenta e1,e2; first antifield 2e1; the second is -3e1-e2.
    # Antisymmetrize the two odd sources and the two odd ghosts in h1* c1 h2* c2 convention.
    separated=(9**4)*direct-(5**4)*crossed
    result=Q(-1,2)*param*separated
    assert result==Q(-53,2430)
    return {"external_source_order":"h1* c1 h2* c2","fixed_tensor_dimension":11,
            "two_distinct_axis_channel_trace":str(direct),"crossed_channel_trace":str(crossed),
            "equal_axis_control":str(contracted(a,a,a,a)),
            "massive_bubble_Taylor_before_tower":str(param),
            "unshifted_loop_angular_crosscheck":[str(i) for i in angular],
            "channel_Q_squared":[9,5],"fully_polarized_two_source_vertex_block":str(result),
            "units":"R*zeta(2)/(pi*(4*pi)^5) times common source/gravity conventions",
            "scope":"two classical metric-source Hessians of the hard supertrace; full U additionally includes the other source distributions and canonical transport"}


if __name__=="__main__":
    import json
    print(json.dumps(certificate(),indent=2))

