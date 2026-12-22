"""Common-routed seven-to-six-line Ward contractions and the central figure-eight corner."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from math import prod
import json
import numpy as np
from E0006_forests import I,Z,A,B,Q,odd,conv,inverse,route,SHAPES,all_zero,probe

# Both T and Q square to zero in this sign test. Its source and Ward remainder are nonzero.
T=odd(np.diag([1,0]).astype(object),np.diag([0,2]).astype(object))
G=Q@T+T@Q
assert not (T@T).any() and G.any()

def make_shape(ns):
    # Branch vertices 0 and 1; each numbered edge follows the oriented path.
    links=[];nextv=2
    for n in ns:
        seq=[0]+list(range(nextv,nextv+n-1))+[1]
        links.extend(zip(seq,seq[1:]));nextv+=n-1
    adj=[(i,j) for i,(a,b) in enumerate(links) for j,(c,d) in enumerate(links)
         if i!=j and (a==c or a==d or b==c or b==d)]
    assert len(links)==7 and len(adj)==20
    return links,adj

def parts(dl,dr,h):
    bl=[odd(A if j==0 else Z,n*I) for j,n in enumerate(dl)]
    br=[odd(B if j==0 else Z,n*I) for j,n in enumerate(dr)]
    left,right=conv([T],br,h),conv(bl,[T],h)
    source=conv(conv(bl,[G],h),br,h)
    mid=conv(conv(bl,[T],h),br,h)
    ward=[Q@x+x@Q if isinstance(x,np.ndarray) else x for x in mid]
    # One-sided external endpoints: delta(h T)=T-h G, delta(T h)=G h-T.
    for j in range(len(dl)):
        assert not (Q@right[j]-right[j]@Q-dl[j]*T+bl[j]@G).any()
        assert not (Q@left[j]-left[j]@Q-G@br[j]+dr[j]*T).any()
    return source,left,right,ward

def total_den(sq,h,skip=None):
    out=[1]
    for i,d in enumerate(sq):
        if i!=skip:out=conv(out,inverse(d,h),h)
    return out

def eval_pair(sq,e,f,h):
    raw=parts(sq[e],sq[f],h)
    base=total_den(sq,h)
    answer=[conv(x,total_den(sq,h,skip),h) for x,skip in zip(raw,(None,e,f,None))]
    for i in (1,2):
        copy=conv(conv(raw[i],sq[(e,f)[i-1]],h),base,h)
        assert all_zero([u-v for u,v in zip(copy,answer[i])])
    assert all_zero([a-b-c+d for a,b,c,d in zip(*answer)])
    return answer

def one_shape(ns):
    links,adj=make_shape(ns)
    combos={i:[] for i in adj};degs=[];samples=[];terms=0;missing=0
    for soft in range(3):
        zero,paths=route(ns,soft,0);p,_=route(ns,soft,1)
        hard=[i for i,v in enumerate(paths) if v!=soft]
        h=11-2*len(hard)+7   # seven-line G upper numerator allowance 25-18
        degs.append(h)
        sq=[]
        for i in range(7):
            u=zero[i] if i in hard else p[i];v=p[i]-u
            sq.append([u@u,2*(u@v),v@v])
        for e,f in adj:
            ans=eval_pair(sq,e,f,h)
            # Shift external monomial degree exactly, and check representative
            # shifted subtraction orders. The matrix identity is coefficientwise.
            shifted=[sum(x[:h-(soft%2)+1]) for x in ans]
            assert not (shifted[0]-shifted[1]-shifted[2]+shifted[3]).any()
            combos[e,f].append(shifted);terms+=h+1
    for (e,f),subtractions in combos.items():
        # The uncontracted forest has three overlapping proper one-loop cycles.
        ds=[[p@p] for p in route(ns,0,1)[0]]
        val=[x[0] for x in eval_pair(ds,e,f,0)]
        combined=[base-sum(row[j] for row in subtractions) for j,base in enumerate(val)]
        assert not (combined[0]-combined[1]-combined[2]+combined[3]).any()
        if np.asarray(combined[3]).any():missing+=1
        if not samples:
            samples=[str(probe(x)+3*x[1,1]+5*x[3,3]) for x in combined]
            assert all(F(x) for x in samples)
    assert missing==len(adj)
    return dict(legs=ns,parent_internal_lines=7,reduced_internal_lines=6,individual_contractions=len(set(i for i,j in adj)),
                oriented_incident_pairs=len(adj),proper_cycle_degrees=degs,coefficientwise_Ward_checks=terms,
                forest_defects_on_dropping_remainder=missing,sample_forest_probes=samples)

def p2(v):return sum(x*x for x in v)
def mul2(a,b,H):
    out=Counter()
    for (i,j),x in a.items():
        for (k,l),y in b.items():
            if i+k<=H[0] and j+l<=H[1]:out[i+k,j+l]+=x*y
    return {p:v for p,v in out.items() if v}
def inv2(a,H):
    out={(0,0):1/F(a[0,0])}
    for g in range(1,sum(H)+1):
        for i in range(H[0]+1):
            j=g-i
            if 0<=j<=H[1]:
                out[i,j]=-out[0,0]*sum(x*out.get((i-k,j-l),0) for (k,l),x in a.items() if k+l)
    assert mul2(a,out,H)=={(0,0):1}
    return out
def affine_sq(x,s,t):
    dot=lambda a,b:sum(v*w for v,w in zip(a,b))
    return {(0,0):p2(x),(1,0):2*dot(x,s),(0,1):2*dot(x,t),
            (2,0):p2(s),(1,1):2*dot(s,t),(0,2):p2(t)}
def figure_eight():
    H=(5,5);k=np.array([7,2],dtype=object);l=np.array([-2,6],dtype=object);z=0*k
    u=np.array([1,2],dtype=object);v=np.array([2,-1],dtype=object)
    x=np.array([2,1],dtype=object);y=np.array([1,1],dtype=object)
    # External momenta are s*u,-s*u on A and t*v,-t*v on B.
    # End momenta of A,B are therefore k+s*x,l+t*y at both branch vertices.
    # C=-(k+l+s*x+t*y) is the line collapsed to the central quartic.
    left=[affine_sq(k,d,z) for d in (x,x+u,x)]
    right=[affine_sq(l,z,d) for d in (y,y+v,y)]
    c=affine_sq(k+l,x,y)
    denom={(0,0):1}
    for line in left+right:denom=mul2(denom,inv2(line,H),H)
    original=mul2(denom,inv2(c,H),H)
    after=mul2(c,original,H)
    assert after==denom and len(after)==36
    wrong=c.copy();wrong[1,1]=0
    lost=mul2(wrong,original,H).get((1,1),0)-after[1,1]
    assert lost and lost==-c[1,1]*original[0,0]
    return dict(two_triangle_mixed_Taylor_orders=H,coefficientwise_equal=len(after),
                full_mixed_coefficient=str(after[1,1]),defect_if_mixed_central_numerator_omitted=str(lost),
                parent_correlated_AB_route='opposite hard loops becomes a two-loop direction after central contraction')
if __name__=='__main__':
    print(json.dumps(dict(routed={k:one_shape(v) for k,v in SHAPES.items()},central=figure_eight()),indent=2))
