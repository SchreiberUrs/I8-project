"""Dimension derivative of the two-loop spectator Gram determinant and sunset residues."""
from fractions import Fraction as Q
from math import factorial,comb
from pathlib import Path
from hashlib import sha256
import json,sys
HERE=Path(__file__).resolve().parent
def half_gamma(k):
    # Gamma(k+1/2)/sqrt(pi)
    assert k>=0
    return Q(factorial(2*k),4**k*factorial(k))
def scalar(D,idx):
    assert D%2==1 and sum(idx)==D and all(2*x<D for x in idx)
    m=(D-1)//2
    a,b,c=idx
    return half_gamma(m-a)*half_gamma(m-b)*half_gamma(m-c)/(2*half_gamma(m)*factorial(a-1)*factorial(b-1)*factorial(c-1))
def normal_mom(j,m):
    # Wishart via first vector's chi-square and its orthogonal complement for the second.
    v=1
    for k in range(j):v*=(m+2*k)*(m-1+2*k)
    return v
def main():
    out=[]
    for j in range(1,9):
        D=11+2*j;a=D//3;b=(D-a)//2;idx=(a,b,D-a-b)
        # Exact interpolation of first derivative from integer-dimensional samples, independent of factor differentiation.
        n=2*j;y=[normal_mom(j,k) for k in range(n+1)]
        deriv=sum(Q((-1)**(k+1),k)*comb(n,k)*y[k] for k in range(1,n+1))
        assert deriv==-factorial(2*j-2)
        res=scalar(D,idx);fin=-2*deriv*res/4**j
        out.append(dict(power=j,indices=idx,dimension=D,derivative=str(deriv),residue_over_pi=str(res),finite_over_pi=str(fin)))
    assert out[0]['finite_over_pi']=='1/1995840'
    # One explicit genuine scalar whose strict and one-spectator cuts are identical to zero.
    print(out[0], 'powers checked',len(out),flush=True)
    if '--save' in sys.argv:
        (HERE/'evanescent-cut-kernel.json').write_text(json.dumps(dict(entries=out,sha256=sha256(Path(__file__).read_bytes()).hexdigest()),indent=2)+'\n',encoding='ascii')
if __name__=='__main__':main()
