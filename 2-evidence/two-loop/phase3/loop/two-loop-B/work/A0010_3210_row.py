"""Transpose the single-connection 3210 detector through Q T. Store sparse
chiral tests in a normalized complex octonion basis, with the low leg
first. This expansion retains the eight-hole norm term at the splice."""
from A0010_3210_primitive import geometry,symbolic,plus,scale,side
from A0010_trace import weight
from itertools import product,permutations
from collections import Counter,defaultdict
from math import prod
from functools import cache
from pathlib import Path
import json
TOP=(1<<24)-1;limits=(2,4,6)
def sgn(a,b):
    count=0
    while a:
        z=a&-a;count+=(b&(z-1)).bit_count();a^=z
    return 1-2*(count&1)
def cseed():
    # Insert the four real covectors in the transformed unit top form.
    # The hard negative top cancels the orientation of the three high tops.
    _,phi=geometry();xs=symbolic(phi);src=plus(scale(xs[2],2),scale(xs[5],3))
    out=Counter();imag=Counter()
    for holes,cf in src.items():
        terms=[(0,0,cf)]
        for bit in (i for i in range(24) if holes>>i&1):
            n=(bit%8)//2;s=(1,1,1,-1)[n];row=[]
            for k,p,c in terms:
                for nbit in (bit&~1,bit|1):
                    b=1<<nbit
                    if k&b:continue
                    q=(p+(bit&1))%4;v=c*sgn(k,b)*(s*(-1 if nbit&1 else 1) if bit&1 else 1)
                    row.append((k|b,q,v))
            terms=row
        for k,p,c in terms:(out,imag)[p%2][k]+=c*(-1 if p>=2 else 1)
    assert not any(imag.values()) and all(v%4==0 for v in out.values())
    return {TOP^k:(v//4)*sgn(k,TOP^k) for k,v in out.items() if v}
def distribution(seed):
    # Work in flavour-major chiral order within each eight-generator spinor.
    # Pairwise moves use exterior comultiplication, preserving all signs.
    groups=[]
    for a in range(8):
        labels=[j for j in range(3) if seed>>(8*j+a)&1]
        groups.append([(-1,0)]+[(j,1<<(8*j+a)) for j in labels])
    return groups
@cache
def expansions(single,start):
    # Four independent paired flavours, group one pair at a time and tensor
    # its configurations. Return the high-to-low transfer sign at this pair.
    spec=[]
    for a in (0,1):spec.append([(-1,0)]+[(j,1<<(2*j+a)) for j in range(3) if single>>(2*j+a)&1])
    result=[]
    for (x,b),(y,c) in product(*spec):
        move=b|c;left=single^move;low=int(x>=0)+2*int(y>=0)
        sign=sgn(move,left)
        if x>=0 and y>=0 and x>y:sign=-sign
        hi=tuple((left>>(2*j))&3 for j in range(3))
        occ=(low,*hi);n=tuple(int(j==x)+int(j==y) for j in range(3))
        result.append((occ,n,sign))
    return result
def perm_high(seed,pm):
    ids=[8*j+2*pm[(a//2)]+a%2 for j in range(3) for a in range(8) if seed>>(8*j+a)&1]
    s=(-1)**sum(x>y for i,x in enumerate(ids) for y in ids[i+1:])
    return sum(1<<i for i in ids),s
def sign_flav(occ,flav):
    # Reordering the three high labels from label to flavour order.
    return [[((occ>>(8*j+2*f))&3).bit_count() for j in range(3)] for f in range(4)]
def seed_groups():
    cs=cseed();seen=set();orbits=[]
    for s,v in sorted(cs.items()):
        if s in seen:continue
        counter=Counter()
        for p in permutations(range(4)):
            k,sg=perm_high(s,p);other=cs.get(k)
            if other is not None:counter[(other*sg)//v]+=1;seen.add(k)
        tup=tuple(sum(((s>>(8*j+2*f))&3)<<(2*j) for j in range(3)) for f in range(4))
        orbits.append((s,v,tup,dict(counter)))
    return orbits
def main():
    src=cseed();orbits=seed_groups()
    return dict(complex_seed_terms=len(src),species_orbits=len(orbits),template_counts=dict(Counter(str(x[3]) for x in orbits)),
                seed_terms={str(k):v for k,v in sorted(src.items())})
if __name__=='__main__':print(json.dumps(main(),indent=2))
