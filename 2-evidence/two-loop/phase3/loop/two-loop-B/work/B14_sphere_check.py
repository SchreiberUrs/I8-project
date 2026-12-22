"""Independent exact degree-six spherical cubature of the sourced bubble in six integer dimensions."""
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, prod
import numpy as np


def interpolation(nodes,vals,x,der=0):
    out=Q(0)
    for i,a in enumerate(nodes):
        rest=[b for j,b in enumerate(nodes) if j!=i]
        denom=prod(a-b for b in rest)
        term=prod(x-b for b in rest) if not der else sum(prod(x-c for c in rest if c!=b) for b in rest)
        out+=vals[i]*Q(term,denom)
    return out


def tensor_at(D,selected,t):
    eta=np.array([-1]+[1]*(D-1),dtype=np.int64)
    E=np.eye(D,dtype=np.int64)
    p,q=E[0]+E[1],E[0]-E[1]
    k=-E[0]+sum((t*E[i] for i in selected),np.zeros(D,dtype=np.int64));l=-2*E[0]-k
    f=lambda v,e:(np.outer(v,e)-np.outer(e,v))*eta
    C=np.array([f(k,e) for e in E]);L=np.array([f(l,e) for e in E])
    dot=lambda X,Y:X.reshape(D,-1)@Y.transpose(0,2,1).reshape(D,-1).T
    tr=lambda R:np.trace(R,axis1=-2,axis2=-1)
    accum=np.zeros(D,dtype=np.int64)
    a=4
    for b,c in product((2,3),repeat=2):
        A,B=f(p,E[b]),f(q,E[c])
        T=8*(dot((A@B+B@A)@C,L)+dot(A@C@B,L))
        T-=2*(tr(A@B)*dot(C,L)+np.outer(tr(A@C),tr(B@L))+np.outer(tr(B@C),tr(A@L)))
        accum+=(1 if b==c else -1)*eta*(T[a,a]*np.diag(T)+T[a,:]*T[:,a])
    accum[a]=0
    sigma=24+8*int(k[1])**2
    return [Q(int(v)*sigma,3) for v in (np.sum(accum),-accum[2],-sum(accum[5:]))]


def cubature(D):
    d=D-1
    # Match the three independent types of even degree-six spherical moment.
    den=(d+2)*(d+4)
    w3=Q(9*(d-1)*(d-2),2*den)
    w2=4*(Q(3*(d-1),den)-Q(2,9)*w3)
    w1=Q(15,den)-w2/4-w3/9
    assert w1+w2+w3==1
    result=[Q(0)]*3
    for k,weight in enumerate((w1,w2,w3),1):
        subtotal=[Q(0)]*3
        for u in range(min(4,k)+1):
            r=k-u
            if r>d-4:continue
            for active in combinations(range(1,5),u):
                selected=active+tuple(range(5,5+r))
                # Sign-evenness and scale interpolation eliminate all square roots in the fixture.
                values=[tensor_at(D,selected,t) for t in range(4)]
                for j in range(3):
                    subtotal[j]+=comb(d-4,r)*interpolation((0,1,4,9),[v[j] for v in values],Q(1,k))
        for j in range(3):
            result[j]+=weight*subtotal[j]/comb(d,k)
    return result


def certificate():
    # Clearing the three spherical denominators gives a polynomial of degree <=4; the
    # only additional factor linear in D is an unrestricted source index trace.
    nodes=(7,8,9,10,11)
    denom=lambda D:(D-1)*(D+1)*(D+3)
    dden=11*13+9*13+9*11
    points={D:cubature(D) for D in (*nodes,12)}
    derivatives=[]
    for j in range(3):
        vals=[points[d][j]*denom(d) for d in nodes]
        assert interpolation(nodes,vals,12)==points[12][j]*denom(12)
        derivatives.append((interpolation(nodes,vals,10,1)-points[10][j]*dden)/denom(10))
    assert points[10][0]==Q(-6799360,3861) and derivatives[0]==Q(9547022336,4969107)
    assert points[10][1:]==[Q(10731520,3861),Q(-27852800,3861)]
    return {'dimensions':list(points),'direct_spherical_results':{str(D):list(map(str,v)) for D,v in points.items()},
            'derivative_at_10':list(map(str,derivatives)),'holdout_dimension':12,
            'blocks':['original_metric_antifield','E22','sum_Eii_in_residual_directions'],
            'method':'sign-symmetric exact three-shell cubature; independent tensor contraction and dimension interpolation'}


if __name__=='__main__':
    import json
    print(json.dumps(certificate(),indent=2))

