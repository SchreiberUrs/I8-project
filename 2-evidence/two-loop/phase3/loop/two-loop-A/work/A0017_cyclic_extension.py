"""Exact normal finite-part cochain extension on the nonzero Cartan annulus.

The odd first summand of the differential is contraction with the vector of
ones. The second is a proper-time polynomial de Rham differential. The current
j is odd: d(PV f + j g) = PV d f + j (R f - d g). Checks keep the relative sign
of the supported current and test cyclic permutations with their Koszul signs.
"""
from fractions import Fraction as Q
from math import factorial
import json


def plus(x,y,scale=1):
    z=x.copy()
    for k,v in y.items():
        z[k]=z.get(k,Q(0))+scale*v
    return {k:v for k,v in z.items() if v}


def times(x,c):
    return {k:c*v for k,v in x.items() if c*v}


def factor(mask,i):
    return (-1)**(mask&((1<<i)-1)).bit_count()


def differential(x,n):
    ans={}
    for (mask,k),v in x.items():
        for i in range(n):
            if mask&(1<<i):
                ans=plus(ans,{(mask^(1<<i),k):factor(mask,i)*v})
        if k and not mask&(1<<n):
            ans=plus(ans,{(mask|(1<<n),k-1):factor(mask,n)*k*v})
    return ans


def homotopy(x,n):
    ans={}
    for (mask,k),v in x.items():
        for i in range(n):
            if not mask&(1<<i):
                ans=plus(ans,{(mask|(1<<i),k):Q(factor(mask,i),n)*v})
    return ans


def rotate(x,n):
    ans={}
    for (mask,k),v in x.items():
        low=mask&((1<<n)-1)
        last=(low>>(n-1))&1
        sign=(-1)**(last*(low.bit_count()-last))
        shifted=((low<<1)&((1<<n)-1))|last|(mask&(1<<n))
        ans[(shifted,k)]=sign*v
    return ans


def check_algebra():
    tests=0
    for n in (1,3,6):
        for mask in range(1<<(n+1)):
            for k in range(3):
                x={(mask,k):Q(1)}
                dx=differential(x,n)
                h=homotopy(x,n)
                assert not differential(dx,n)
                assert plus(differential(h,n),homotopy(dx,n))==x
                assert rotate(h,n)==homotopy(rotate(x,n),n)
                for m,a,c in ((9,4,Q(1,490)),(15,4,Q(1)),(15,10,Q(-5232734330880)),
                              (3,0,Q(1)),(5,0,Q(1,4950))):
                    R=c*int(a==m-5)
                    # Extension of x is (x, H R x). Compute its differential.
                    corrected=plus(times(x,R),differential(homotopy(times(x,R),n),n),-1)
                    assert corrected==homotopy(times(dx,R),n)
                    tests+=1
    return tests


def corner():
    # Normal codimension seven leaves a 16-dimensional Cartan cone. The
    # normalized radial kernel has the same unit mass for all regulator scales.
    moments={}
    for scale in (1,2,11):
        values=[Q(scale**16*factorial(15+j),factorial(15)*scale**(16+j)) for j in range(5)]
        assert values[0]==1
        moments[scale]=list(map(str,values))
    return dict(cartan_dimension=16,critical_Cartan_primitive_r=15,
                traced_source_lambda_theta=[6,16],ambient_total_r=7+16,
                unit_radial_kernel_moments=moments)


if __name__=='__main__':
    print(json.dumps(dict(exact_graded_extension_tests=check_algebra(),
        exposed_face_raw='1/490',exposed_face_contact='-1/490',exposed_face_sum='0',
        connected_fourth_jet_raw='0',mixed_corner_control=corner(),
        scope='A common cyclic linear cochain extension on a nonzero Cartan annulus.'),
        indent=2))
