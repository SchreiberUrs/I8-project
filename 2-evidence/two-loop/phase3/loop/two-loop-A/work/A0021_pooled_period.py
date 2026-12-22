"""Pool physical and ghost numerators over the same denominators and measure all three phases."""
from time import perf_counter
from collections import defaultdict
from fractions import Fraction as Q
from math import gcd
import sys,json
import A0012_multiray_cs as cs
import A0012_multiray_fp as fp
from A0012_multiray_period import exp_poly,project,algebra,shifts,dtype
from A0019_primitive_price import load
from A0013_angular_transfer import controls
def build(n):
    if n==10:
        k=6;p=cs.inputs(k);names=('A0012-multiray-cs-6','A0012-multiray-fp-6')
        refs=[load(k) for k in names]
    else:
        ref=load('A0012-lower-periods-'+str(n));k=ref['rank']
        refs=[ref['families'][s]['period'] for s in ('physical','FP')];p=refs[0]['momenta']
    t=perf_counter();s=shifts(p);R,x,B,O=algebra(k);sg=dtype(k);q2=sum((a*z*z for a,z in zip(sg,x)),B+O)
    T,U=cs.longtrace(k,p,s);a,b=4525632,-6811776
    H=q2*q2*T;S=q2*T;E=q2*U
    one=[(0,1,H,a+b,0),(0,2,H,-(a+b),0),(1,0,S,-11*a-4*b,-2*a),(1,0,E,0,-2*b)]
    t1=perf_counter();norm=tuple(sg)+(B,O);A={0:R.constant(1)};zero=R.constant(0)
    for i,(v,shift) in enumerate(zip(p,s[1:])):
        A=fp.right(A,(*v,0,0),norm,zero)
        c=1 if i%2 else -1
        A=fp.right(A,tuple(c*(j+y) for j,y in zip(x,shift))+(1,c),norm,zero)
    a,b=1536,-5376;S=q2*A[0];H=q2*S
    two=[(0,2,H,a+b,0),(0,3,H,-a-b,0),(1,0,S,11*a+b,2*a),(1,1,S,-13*(a+b),-2*(a+b))]
    t2=perf_counter()
    expected=[[Q(d['strict']),Q(d['normal_residue'])] for d in refs]
    return k,s,R,[one,two],expected,[t1-t,t2-t1]
def once(n):
    controls();k,s,R,source,expected,numerator=build(n);t=perf_counter()
    # Fixed degree-2 transverse kinetic mark. Form numerator polynomials in common slots.
    # Every projector/endpoint component carries its own fixed source slot.
    zero=R.constant(0);by={};weights=(5,-7)
    for group,w in zip(source,weights):
        for pair,v,p,m,dm in group:
            a,b=by.get((pair,v),(zero,zero));by[pair,v]=a+w*m*p,b+w*dm*p
    t1=perf_counter();out=[]
    # Transform each universal monomial only once. It may appear in many slots and species.
    # Integer arithmetic handles the variances before the projective rational functional.
    from A0012_multiray_period import oned,radial
    from itertools import product
    from math import prod
    coord=defaultdict(list)
    for si,(pair,v) in enumerate(by):
        for pos,poly in enumerate(by[pair,v]):
            for e,coef in poly.terms():coord[tuple(map(int,e))].append((si,pos,int(coef)))
    D=[defaultdict(lambda:[0,0]) for _ in by];sg=dtype(k)
    for e,entries in coord.items():
        b,o=e[-2:];rb=radial(3,b)[0];rv,dv=radial(8-k,o)
        for bits in product(*(oned(i,x) for i,x in zip(e,sg))):
            key=(tuple(p[0] for p in bits),b+o+sum(p[1] for p in bits));base=rb*prod(z[2] for z in bits)
            for j,pos,coeff in entries:
                v=base*coeff;dd=D[j][key]
                if pos==0:dd[0]+=v*rv;dd[1]+=v*dv
                else:dd[1]+=v*rv
    for (pair,v),data in zip(by,D):out.append((pair,v,data,1,0))
    t2=perf_counter();value,ct=project(s,out);t3=perf_counter()
    want=[sum(w*z[i] for w,z in zip(weights,expected)) for i in (0,1)]
    assert value==want
    old=[[len(p.to_dict()) for _,_,p,_,_ in group] for group in source]
    return dict(valence=n,tangent_rank=k,coefficients=weights,independent_physical_and_FP=[list(map(str,z)) for z in expected],
        strict_and_normal=list(map(str,value)),raw_poly_sizes=old,merged_monomials=len(coord),Gaussian_output_slots=len(by),
        Gaussian_terms=[len(row) for row in D],projective_keys=ct,numerator_seconds=numerator,
        merge_seconds=t1-t,Gaussian_seconds=t2-t1,projective_seconds=t3-t2,seconds=t3-t+sum(numerator))
def main():
    rs=[once(n) for n in map(int,sys.argv[1:])]
    print(json.dumps(dict(rows=rs,scope='Two different signed CJS/FP words on the same denominators. Independent complete historical integrators supply both rational values. Weighted common-slot sum is formed before either integration phase.'),indent=2))
if __name__=='__main__':main()

