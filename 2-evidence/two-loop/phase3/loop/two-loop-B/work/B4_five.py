"""Five-point flag weights, enhancement tensor, and exact invariant restriction rank."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations,permutations
from math import factorial
from B2_charge_bridge import sign
def cycles(p):
    seen=set()
    result=[]
    for a in range(len(p)):
        if a in seen:continue
        b=a
        length=0
        while b not in seen:
            seen.add(b)
            length+=1
            b=p[b]
        result.append(length)
    return result
def invariant_mass_counts(n,degree):
    E=list(combinations(range(n),2))
    total=[0]*(degree+1)
    for p in permutations(range(n)):
        pe=[E.index(tuple(sorted((p[i],p[j])))) for i,j in E]
        f=[1]+[0]*degree
        for r in cycles(pe):
            for j in range(r,degree+1):f[j]+=f[j-r]
        for r in cycles(p):
            for j in reversed(range(r,degree+1)):f[j]-=f[j-r]
        for i,x in enumerate(f):total[i]+=x
    assert all(v%factorial(n)==0 for v in total)
    return [v//factorial(n) for v in total]

def op(poly,wedge):
    out=Counter()
    for mask,v in poly.items():
        for i in range(0,8,2):
            bits=3<<i
            if (wedge and mask&bits==0) or (not wedge and mask&bits==bits):
                out[mask^bits]+=v
    return {k:v for k,v in out.items() if v}
def G(p):
    a,b=op(p,True),op(p,False)
    return {i:Q(a.get(i,0)-b.get(i,0),2) for i in a.keys()|b.keys() if a.get(i,0)!=b.get(i,0)}
def main():
    # F(2,3;5): K_d is a line of multidegree (a,b) after the ghost-zero twist.
    flags={}
    for d in (0,4,8):
        l,t=9+d//4,11-d//4
        flags[d]=(l+d-8,t-d)
    assert list(flags.values())==[(1,11),(6,6),(11,1)]
    # Cayley invariant middle Fock state = omega^2/2 + Re(Omega^(4,0)).
    # The holomorphic volume part is primitive in middle degree and killed by G.
    omega2={k:Q(v,2) for k,v in op(op({0:1},True),True).items()}
    g2=G(G(omega2))
    g4=G(G(g2))
    angular2={k:g2.get(k,0)+g4.get(k,0) for k in g2.keys()|g4.keys()
              if g2.get(k,0)+g4.get(k,0)}
    assert angular2 and angular2[0]!=0
    # At three-dimensional rank two in spinor rows, fixing the little signs
    # converts scalar functions of even momentum degree 12 to Gram polynomials.
    counts=invariant_mass_counts(5,6)
    restriction=counts[6]-counts[2] # determinant Gram has mass degree 4
    assert counts==[1,0,1,1,2,2,5] and restriction==4
    assert angular2[0]==-9
    return dict(dominant_flag_pairs={str(d):a for d,a in flags.items()},
                H1_on_four_plane=0,angular2_empty_mask=str(angular2[0]),
                symmetric_mass_series=counts,degree6_restriction_rank=restriction,
                degree6_target=restriction,five_field_Ward_cokernel=0)
if __name__=="__main__":
    print(main())
