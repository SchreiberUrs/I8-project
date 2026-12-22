"""Literal denominator orbits and a kinematics-independent exact two-loop scalar vacuum library."""
from fractions import Fraction as F
from hashlib import sha256
from itertools import product,permutations
from math import factorial,comb
from time import perf_counter
import json
from A0004_tensor import radial
from A0021_portfolio import geometry
from A0013_angular_transfer import controls
def literal(n,d):
    unique=set();raw=0
    for a in range(d+1):
        for b in range(d+1-a):
            c=d-a-b
            for w in product(range(d+2),repeat=n):
                q=[0]*(d+2)
                for i,j in enumerate(w):q[j]|=1<<i
                if any(x==0 for x in q[2:]):continue
                p=(tuple(q[2:2+a]),tuple(q[2+a:2+a+b]),tuple(q[2+a+b:]));raw+=1
                left=(q[0],q[1],tuple(sorted(p)))
                right=(q[1],q[0],tuple(sorted(z[::-1] for z in p)))
                unique.add(min(left,right))
    assert len(unique)==geometry(n,d)
    return raw,len(unique)
def ga(z):
    return F(factorial(2*z),4**z*factorial(z)) if z>=0 else F((-4)**(-z)*factorial(-z),factorial(-2*z))
def main():
    controls();st=perf_counter();orbits={}
    for n in range(6):orbits[n]=[literal(n,d) for d in range(n+1)]
    tt=perf_counter();keys=[];repeated=0;parts=[]
    for r in range(23):
        dim=11+2*r;h=(dim-1)//2;count=0
        for a in range(1,dim):
            for b in range(a,dim):
                c=dim-a-b
                if c<b:break
                v=radial(dim,a,b,c)
                w=ga(h-a)*ga(h-b)*ga(h-c)/(2*ga(h)*factorial(a-1)*factorial(b-1)*factorial(c-1))
                assert v==w
                for j in set(permutations((a,b,c))):
                    assert radial(dim,*j)==v;repeated+=1
                keys.append([r,a,b,c,str(v)]);count+=1
        parts.append(count)
    common=sha256(json.dumps(keys,separators=(',',':')).encode()).hexdigest()
    sr=[sum(geometry(n,d) for d in range(n+1)) for n in range(11)]
    print(json.dumps(dict(literal_external_labelled_theta_orbits=orbits,geometries_by_valence=sr,
        maximal_denominators=13,maximal_original_numerator_indices=24,maximal_external_Taylor_degree=20,
        maximal_Gaussian_pairs=22,universal_unordered_scalar_keys=len(keys),ordered_cross_checks=repeated,
        radial_keys_by_pair_degree=parts,exact_radial_table_sha256=common,scalar_library_seconds=perf_counter()-tt,
        rank_eight_nine_field_independent_Mandelstams=27,unrestricted_degree_nine_scalar_monomials=comb(35,9),
        scope='For a homogeneous theta Taylor monomial. The Gaussian pairing rises on the three edges, followed by the common critical odd-dimensional scalar beta. Kinematic numerators, shifted-denominator Taylor coefficients and tensor contractions remain reading dependent.',
        seconds=perf_counter()-st),indent=2))
if __name__=='__main__':main()

