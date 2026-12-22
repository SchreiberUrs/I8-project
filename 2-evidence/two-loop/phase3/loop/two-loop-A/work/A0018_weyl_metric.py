"""One raw CJS canonical symbol coefficient; no matched row or full run.

All 55 symmetric-metric canonical pairs are included in d=10. The overall
normalizations of the DeWitt term and the vielbein SUSY variation are stripped.
The Darboux gravitino and the ordinary SUSY parameter are held fixed.
"""
from fractions import Fraction as Q
from math import factorial
from time import process_time
import json
import numpy as np


def closed(d):
    # See the completeness contractions in NOTE-4.
    return Q(-3*(2*d**3-15*d+4),16*(d-1))


def tensor(d,U):
    labels=[(i,j) for i in range(d) for j in range(i,d)]
    E=np.zeros((len(labels),d,d),dtype=np.int64)
    dual2=np.zeros_like(E)
    for a,(i,j) in enumerate(labels):
        E[a,i,j]=E[a,j,i]=1
        dual2[a,i,j]=dual2[a,j,i]=1+(i==j)
    e=E.trace(axis1=1,axis2=2)
    t=dual2.trace(axis1=1,axis2=2)
    dj=dual2.reshape(len(labels),-1)
    ej=E.reshape(len(labels),-1)
    ee=ej@ej.T
    de=dj@ej.T
    assert np.array_equal(de,2*np.eye(len(labels),dtype=np.int64))
    dd=dj@dj.T
    total=0
    for j in range(len(labels)):
        for k in range(j,len(labels)):
            mixed=dual2[j]@dual2[k]+dual2[k]@dual2[j]
            # 4(d-1) H_{g_i,p_j,p_k}. The dual p direction is dual2/2.
            H=2*(d-1)*(ej@mixed.ravel())-2*(de[:,j]*t[k]+de[:,k]*t[j])-e*((d-1)*dd[j,k]-t[j]*t[k])
            h=E[j]@E[k]+E[k]@E[j]
            # 16 d_j d_k [det(g)^(-1/4) sqrt(g) U sqrt(g)] at g=I.
            M=(e[j]*e[k]+4*ee[j,k])*U
            M=M-2*(e[j]*(E[k]@U+U@E[k])+e[k]*(E[j]@U+U@E[j]))
            M=M-2*(h@U+U@h)+4*(E[j]@U@E[k]+E[k]@U@E[j])
            S=dj@M.ravel()
            # Widen before accumulation. Bound each int64 intermediate/multiply.
            assert int(abs(H).max())<10**5 and int(abs(S).max())<10**6
            total+=(1+(j!=k))*sum(int(a)*int(b) for a,b in zip(H,S))
    return Q(3*total,128*(d-1))


def gram(d):
    # Orthonormal Sym^2 basis, t_i=tr E_i. Columns are B,C,D, rows A,B,C,D.
    m=Q(d*(d+1),2);lam=Q(1,d-1)
    mat=[[4*m,2*m,2*d],[2*d*(m+1),2*d,2*d*d],
         [2*d,d*m,d*d],[2*d*d,d*d,d**3]]
    lhs=[1,-lam,-Q(1,2),lam/2];rhs=[-Q(1,4),Q(1,4),Q(1,16)]
    return Q(6,d)*sum(x*mat[i][j]*y for i,x in enumerate(lhs) for j,y in enumerate(rhs))


def run():
    t0=process_time()
    assert all(gram(d)==closed(d) for d in range(2,60))
    tested=0
    for d in (2,3,4,6,10):
        i,j=np.indices((d,d));U=(3*i+3*j+2*i*j+7)%11-5
        assert np.array_equal(U,U.T)
        assert tensor(d,U)==closed(d)*int(np.trace(U))
        tested+=1
    d=10
    trless=np.ones((d,d),dtype=np.int64)-np.eye(d,dtype=np.int64)
    assert tensor(d,trless)==0
    unit=np.zeros_like(trless);unit[0,0]=1
    tick=process_time()
    result=tensor(d,unit)
    elapsed=process_time()-tick
    assert result==Q(-309,8)
    bare=-result/24
    assert bare==Q(103,64)
    # K_s(x)=(4 pi s)^(-5) exp(-x^2/(4s)); only the normalized p^20 term.
    profile=Q(1,3**5*3**10*factorial(10))
    assert profile==Q(1,52069313721600)
    return dict(physical_block='Pgrav^3(H_DeWitt,S_p), S_p generating the ordinary variation of g',
                dimensions=[2,3,4,6,10],nontrivial_tensor_tests=tested,tracefree_read='0',
                canonical_metric_pairs=55,ordered_metric_triples=55**3,
                d10_trace_coefficient=str(result),minus_one_24=str(bare),
                all_dimension_formula='-3*(2*d^3-15*d+4)/(16*(d-1)) times tr(U)',
                gaussian_coefficient_times_4pi_to_10=str(profile),
                finite_raw_transfer_times_4pi_to_10=str(bare*profile),
                G1_source=None,matched_detector_value=None,
                one_tensor_cpu_seconds=round(elapsed,4),all_tests_cpu_seconds=round(process_time()-t0,4))


if __name__=='__main__':
    print(json.dumps(run(),indent=2))
