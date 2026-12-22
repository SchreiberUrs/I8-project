"""Exact matched Taylor forests for the marked source and its two contracted lines.
The scalar propagator routing is that of the two double boxes. The finite
supermatrices test the Ward operator signs with nonzero numerators, contacts
and remainder. No loop integral is used.
"""
from fractions import Fraction as F
from math import prod
import json
import numpy as np

I=np.eye(2,dtype=object);Z=0*I
def odd(top,bottom):
    return np.block([[Z,top],[bottom,Z]])
Q=odd(I,Z)
T=odd(np.array([[2,1],[-1,3]],dtype=object),np.array([[1,-2],[3,1]],dtype=object))
K=Q@T+T@Q
A=np.array([[1,2],[0,1]],dtype=object)
B=np.array([[1,0],[3,2]],dtype=object)
EX=[(1,2),(3,-1),(-2,4),(-2,-5)]
P=np.array([7,2],dtype=object)
L=np.array([-2,6],dtype=object)
SHAPES={'planar':(3,3,1),'nonplanar':(3,2,2)}

def mul(a,b): return a@b if isinstance(a,np.ndarray) and isinstance(b,np.ndarray) else a*b

def conv(a,b,h):
    return [sum((mul(a[j],b[k-j]) for j in range(max(0,k-len(b)+1),min(len(a)-1,k)+1)),0)
            for k in range(h+1)]

def inverse(d,h):
    out=[1/F(d[0])]
    for n in range(1,h+1): out.append(-out[0]*sum(d[j]*out[n-j] for j in range(1,min(n,len(d)-1)+1)))
    assert conv(d,out,h)==[1]+[0]*h
    return out

def route(ns,soft,t):
    # At t=1 all three forest routings reach exactly the same momenta.
    # Orient the left endpoint as k,l,-k-l; add each incoming physical
    # momentum at its actual outer vertex along the corresponding path.
    if soft==0: k,l=t*P,L
    elif soft==1: k,l=P,t*L
    elif soft==2: k,l=P,-P+t*(P+L)
    else: raise ValueError(soft)
    roots=(k,l,-k-l)
    e=0;ans=[];paths=[];ends=[]
    for ix,n in enumerate(ns):
        v=roots[ix].copy()
        for j in range(n):
            ans.append(v.copy());paths.append(ix)
            if j<n-1:
                v=v+t*np.array(EX[e],dtype=object);e+=1
        ends.append(v)
    assert e==4 and not any(sum(ends))
    return ans,paths

def numerators(dL,dR,h):
    bL=[odd(A if i==0 else Z,d*I) for i,d in enumerate(dL)]
    bR=[odd(B if i==0 else Z,d*I) for i,d in enumerate(dR)]
    source=conv(conv(bL,[K],h),bR,h)
    left=conv([T],bR,h);right=conv(bL,[T],h)
    tri=conv(conv(bL,[T],h),bR,h)
    ward=[Q@a+a@Q if isinstance(a,np.ndarray) else 0*a for a in tri]
    return [source,left,right,ward]

def all_zero(p): return all(not np.asarray(a).any() for a in p)

def probe(a): return a[0,0]+2*a[2,2]

def calc(ns,soft):
    zero,paths=route(ns,soft,0);one,_=route(ns,soft,1)
    for alt in range(3):
        again,_=route(ns,alt,1)
        assert all(np.array_equal(a,b) for a,b in zip(again,one))
    edges=len(paths)
    hard=[e for e,i in enumerate(paths) if i!=soft]
    # Deliberate common upper degree from the raw five residual orders.
    h=11-2*len(hard)+5
    sq=[]
    for e in range(edges):
        u=zero[e] if e in hard else one[e]
        v=one[e]-u
        sq.append([u@u,2*(u@v),v@v])
    # Adjacent edges 0 and 1 meet at the first marked A-chain vertex.
    li,ri=0,1
    nums=numerators(sq[li],sq[ri],h)
    polys=[]
    for n,omit in zip(nums,[None,li,ri,None]):
        den=[1]
        for e,d in enumerate(sq):
            if e!=omit: den=conv(den,inverse(d,h),h)
        polys.append(conv(n,den,h))
    residual=[polys[0][j]-polys[1][j]-polys[2][j]+polys[3][j] for j in range(h+1)]
    assert all_zero(residual)
    # Check both canceled-denominator series independently in the original
    # seven-edge common denominator, including every scalar contact factor.
    common=[1]
    for d in sq: common=conv(common,inverse(d,h),h)
    for n,e,final in [(nums[1],li,polys[1]),(nums[2],ri,polys[2])]:
        original=conv(conv(n,sq[e],h),common,h)
        assert all_zero([a-b for a,b in zip(original,final)])
    # Keep the powers of the compulsory external R0's belonging to this
    # subgraph before truncating. One arbitrary degree shift per subgraph
    # would give incorrect numerator/contracted-co-graph matching.
    fixed=sum(ns[i]-1 for i in range(3) if i!=soft)-int(soft!=0)
    assert 0<=fixed<=3 and fixed<=h
    take=lambda poly: sum(poly[:h-fixed+1])
    projected=[take(row) for row in polys]
    assert not np.asarray(projected[0]-projected[1]-projected[2]+projected[3]).any()
    assert all(np.asarray(x).any() for x in projected)
    assert np.asarray(projected[3]).any()
    values=[probe(x) for x in projected]
    assert all(values) and len(set(values))==4
    actual=[sum(d) for d in sq]
    orig=numerators([actual[li]],[actual[ri]],0)
    bare=[]
    for n,omit in zip(orig,[None,li,ri,None]):
        bare.append(n[0]*F(1,prod(x for e,x in enumerate(actual) if e!=omit)))
    assert not (bare[0]-bare[1]-bare[2]+bare[3]).any()
    return projected,bare,dict(soft_path=soft,hard_lines=len(hard),degree=h,compulsory_degrees=fixed,
        all_series_orders_zero=h+1,co_graph_values=list(map(str,values)))

def main():
    out={}
    for name,ns in SHAPES.items():
        kept=[];whole=[];rows=[]
        for i in range(3):
            t,w,c=calc(ns,i);kept.append(t);whole.append(w);rows.append(c)
        assert all(np.array_equal(x,y) for w in whole[1:] for x,y in zip(whole[0],w))
        # All three proper cycles overlap; the proper forest has only
        # the empty term and the three single-subgraph Taylor terms.
        graph=[whole[0][j]-sum(col[j] for col in kept) for j in range(4)]
        assert not (graph[0]-graph[1]-graph[2]+graph[3]).any()
        assert all(np.asarray(x).any() for x in graph)
        values=[probe(x) for x in graph]
        assert all(values) and len(set(values))==4
        out[name]=dict(subgraphs=rows,probe='X00+2 X22',forest_values=list(map(str,values)),
                       forests_match=True,defect_if_Ward_term_omitted=str(-values[3]))
    print(json.dumps(out,indent=2))

if __name__=='__main__':
    main()
