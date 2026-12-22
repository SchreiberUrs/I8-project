"""Lowest spinor-slot coefficient in a classical constitutive law with unit X8 forcing.
Exterior-algebra construction from the companion torsion and spectral computations.
All spinor products below are over the rationals.
"""
from fractions import Fraction as Q
from collections import Counter
from itertools import combinations
from functools import cache
def gamma(a,m):
    if a==10:return m,1-2*(m.bit_count()%2)
    j=a//2;bit=1<<j
    if bool(m&bit)!=bool(a%2):return m,0
    return m^bit,(-1)**((m%bit).bit_count())
def charge(m):
    sg=1
    for j in reversed(range(5)):
        b=1<<j;sg*=(-1)**((m%b).bit_count()+int(bool(m&b)));m^=b
    return m,sg
@cache
def anti(ix,m):
    if not ix:return {m:Q(1)}
    # Repeated axes are excluded by construction. Opposite Witt axes need
    # the full alternating Clifford product even when the indices differ.
    result=Counter()
    for j,a in enumerate(ix):
        for k,v in anti(ix[:j]+ix[j+1:],m).items():
            c,s=gamma(a,k)
            result[c]+=(-1)**j*s*v/len(ix)
    return {k:v for k,v in result.items() if v}
@cache
def quad(ix):
    d=Counter()
    for col in range(32):
        for v,x in anti(tuple(ix),col).items():
            i,s=charge(v);d[tuple(sorted((i,col)))]+=s*x
    return {k:v for k,v in d.items() if v}
def sg(seq):return (-1)**sum(x>y for j,x in enumerate(seq) for y in seq[j+1:])
def flip(a):return a^1 if a<10 else 10
def lower(a):return 2 if a<10 else 1
def up(a):return Q(1,lower(a))
def idxsort(A):return tuple(sorted(A)),sg(A)
def blocks(flux,curvature_scale):
    # Lower two-form indices ab, then raise the first for the tangent trace.
    terms={}
    for a,b in combinations(range(11),2):
        r=Counter()
        for F,f in flux.items():
            if a in F and b in F:
                cd=tuple(j for j in F if j not in (a,b));m=2*f*sg((a,b)+cd)
                for mon,v in quad(cd).items():r[mon]+=m*v
            # F^{cdef} Gamma_abcdef is summed in the frame dual to F.
            # The four raising and four lowering factors there cancel, as
            # do the 4! and the displayed 1/24. Keep the order of F.
            g=(flip(a),flip(b))+F
            if len(set(g))==6:
                t,sgn=idxsort(g);m=f*lower(a)*lower(b)*sgn
                for mon,v in quad(t).items():r[mon]+=m*v
        for mon,v in r.items():
            if v:
                terms.setdefault(mon,Counter())[flip(a),b]+=v*up(a)*curvature_scale
                terms.setdefault(mon,Counter())[flip(b),a]-=v*up(b)*curvature_scale
    return {u:{i:z for i,z in row.items() if z} for u,row in terms.items()}
def mm(a,b):
    z=Counter()
    for (i,j),x in a.items():
        for (k,t),y in b.items():
            if j==k:z[i,t]+=x*y
    return {i:v for i,v in z.items() if v}
def trace2(a,b):return sum((v*b.get((j,i),0) for (i,j),v in a.items()),Q(0))
def coeff_reader(R):
    @cache
    def pair(i,j):return mm(R[i],R[j])
    @cache
    def trace(i,j):return trace2(R[i],R[j])
    @cache
    def divs(S):
        return tuple((p,tuple(keep)) for p in sorted(set(combinations(S,2))) if p in R
                     for keep in [sorted((Counter(S)-Counter(p)).elements())])
    @cache
    def coeff(S):
        ans=Q()
        for a,t in divs(S):
            for b,u in divs(t):
                for c,d in divs(u):
                    if d in R:
                        ans+=trace2(pair(a,b),pair(c,d))-trace(a,b)*trace(c,d)/4
        return ans
    return coeff

if __name__ == "__main__":
    flux = {(0,2,4,6):Q(2), (4,5,8,10):Q(2)}
    coefficient = coeff_reader(blocks(flux,Q(1,6)))((0,)*6+(31,)*2)
    assert coefficient == Q(16,81)
    value = coefficient / 8**4
    assert value == Q(1,20736)
    print("First-layer witness", value)
