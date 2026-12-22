"""Independent five-wave transverse representation count and canonical closed-density subtraction."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement, permutations, product
from hashlib import sha256
from pathlib import Path
import json
from B10_normal_trace import W, fmpq, fmpq_mat

def add(weights):
    return tuple(sum(v) for v in zip(*weights))
def value(p):
    f=sum(i==j for i,j in enumerate(p))
    e=sum({p[i],p[j]}=={i,j} for i,j in combinations(range(5),2))
    return e-f
def power(p,j):
    a=tuple(range(5))
    for _ in range(j):
        a=tuple(p[k] for k in a)
    return a
def symmetric_character(p,n):
    h=[1]
    for k in range(1,n+1):
        s=sum(value(power(p,j))*h[k-j] for j in range(1,k+1))
        assert s%k==0;h.append(s//k)
    return h[n]
def main():
    spin=list(product((-1,1),repeat=3))
    vec=[(0,0,0)]+[tuple(sign*2*int(i==j) for i in range(3)) for j in range(3) for sign in (-1,1)]
    lhs=Counter(add(a) for a in combinations(spin,4))
    sym=Counter(add(a) for a in combinations_with_replacement(vec,2))
    sym[0,0,0]-=1
    rhs=Counter({(0,0,0):1})+Counter(vec)+sym+Counter(add(a) for a in combinations(vec,3))
    assert lhs==rhs
    s=a=0
    for p in permutations(range(5)):
        sign=(-1)**sum(x>y for i,x in enumerate(p) for y in p[i+1:])
        s+=symmetric_character(p,6);a+=sign*symmetric_character(p,4)
    assert (s,a)==(600,0)
    src=W/'B9-quintic-gram-recheck.json';J=json.loads(src.read_bytes())
    M=fmpq_mat([[fmpq(v) for v in row] for row in J['derived_polynomials']])
    inv=M.inv()
    assert M*inv==fmpq_mat([[int(i==j) for j in range(5)] for i in range(5)])
    out=dict(exterior_four_spin7_dimensions=[1,7,27,35],mass_sextics=s//120,alternating_mass_quartics=a//120,
      orbit_monomials=J['orbit_monomials'],closed_density_to_mass_determinant=str(M.det()),
      row_vector_mass_to_closed_density=[[str(inv[i,j]) for j in range(5)] for i in range(5)],
      inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),src,W/'B9-quintic-gram.json',W/'B10-quartic-ward.json')})
    dst=W/'B10-quintic-ward.json'
    dst.write_text(json.dumps(out,indent=2)+'\n',encoding='utf-8')
    print(M.det(),s//120,a//120,sha256(dst.read_bytes()).hexdigest())
if __name__=='__main__':
    main()
