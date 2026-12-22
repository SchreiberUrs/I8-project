"""Express the four full flags in B5's four invariant longitudinal
polynomials. The remaining modular row has a one-direction realization."""
from A0010_verify_matrix import read,W,P,piv
from A0010_longitudes import FLAGS,controls
from math import prod
from itertools import combinations
from fractions import Fraction as Q
import numpy as np,json
def flags(qq):
    def cp(r):return [-r[1],r[0],r[1]-r[0]]
    D,_,A,B=map(cp,qq)
    def k(*xs):return sum(prod(v) for v in zip(*xs))
    return [k(A,D)*k(B,B)*k(D,D),k(A,B)*k(B,D)*k(D,D),k(A,D)*k(B,D)**2,k(A,B,B)*k(D,D,D)]
def inverse(rr):
    n=len(rr);m=[[Q(v) for v in r]+[Q(i==j) for j in range(n)] for i,r in enumerate(rr)]
    for i in range(n):
        j=next(j for j in range(i,n) if m[j][i]);m[i],m[j]=m[j],m[i]
        z=m[i][i];m[i]=[x/z for x in m[i]]
        for j in range(n):
            if i!=j:
                v=m[j][i];m[j]=[x-v*y for x,y in zip(m[j],m[i])]
    return [r[n:] for r in m]
def main():
    controls();data=read(W/'A0010-matrix-final.json')
    U=[flags(q) for q in FLAGS];V=inverse(U)
    red=lambda x:x.numerator*pow(x.denominator,-1,P)%P
    rr=np.column_stack((data['homogeneous_columns'],[r['initialized'] for r in data['reference']]))
    a=np.array([[red(x) for x in r] for r in V],dtype=np.int64)@rr%P
    target=flags([[1,0]]*4);assert target==[8,8,8,0]
    weights=[sum(Q(x)*r[i] for x,r in zip(target,V)) for i in range(4)]
    assert np.array_equal((np.array(target)@a)%P,(np.array([red(x) for x in weights])@rr)%P)
    assert not np.any(np.array(target)@a%P) and len(piv(rr)[0])==3
    # A common inversion-free polarization on this ray pairs every soft
    # right spinor with the first hard right spinor.
    return dict(invariant_evaluation=U,coefficient_rows=a.tolist(),order=['h'+str(i) for i in range(8)]+['fixed GX'],
                special_flag=[1,0],special_evaluation=target,weights_on_full_flags=list(map(str,weights)),
                modular_kernel_in_coefficients=[1,1,1,0],lower_and_augmented_rank_mod_p=3)
if __name__=='__main__':print(json.dumps(main(),indent=2))

