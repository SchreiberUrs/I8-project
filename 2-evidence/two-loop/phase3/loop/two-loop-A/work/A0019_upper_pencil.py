"""Twelve rational plane comparisons and 289 regular stationary lifts per direction.

Exact Gram, Fourier symbol degrees, all channel units, plus the universal
Laurent and contact-interpolation weights. This is classical calibration
of the leading ten-field upper, not an evaluation of quantum amplitudes.
"""
from fractions import Fraction as Q
from functools import reduce
from itertools import combinations
from math import gcd,lcm
from pathlib import Path
from random import Random
from time import perf_counter
import hashlib
import json
import physical_gravitino_cut
import numpy as np
from flint import fmpq,fmpq_mat,fmpq_poly
from functools import lru_cache
from A0012_onepoint_upper import chart
from A0012_nine_plane import R
from A0013_angular_transfer import controls
ROOT=Path(__file__).resolve().parent
K=6;DEGREE=288;P=1000003

def aspoly(a):
    a=Q(a)
    return fmpq_poly([a.numerator],a.denominator)
def qp(coeff):
    d=lcm(*(Q(x).denominator for x in coeff))
    return fmpq_poly([int(Q(x)*d) for x in coeff],d)
def add(*v):return [sum(a) for a in zip(*v)]
def sc(z,v):return [z*x for x in v]
def mv(G,v):return [sum(a*b for a,b in zip(row,v)) for row in G]
@lru_cache(None)
def gram_flint(rows):return tuple(tuple(fmpq(str(z)) for z in row) for row in rows)
def ip(x,y,G):
    if any(isinstance(z,fmpq_poly) for v in (x,y) for z in v):
        g=gram_flint(tuple(map(tuple,G)))
        xx=[z if isinstance(z,fmpq_poly) else fmpq(str(z)) for z in x]
        yy=[z if isinstance(z,fmpq_poly) else fmpq(str(z)) for z in y]
        return sum(a*b for a,b in zip(xx,mv(g,yy)))
    return sum(a*b for a,b in zip(x,mv(G,y)))
def compact(v):
    d=lcm(*(z.denominator for z in v));v=[int(z*d) for z in v]
    g=reduce(gcd,map(abs,v));return [z//g for z in v] if g else v
def residue(q):
    a=Q(str(q));return a.numerator*pow(a.denominator,-1,P)%P
def sha(a):return hashlib.sha256(json.dumps(a,separators=(',',':'),ensure_ascii=True).encode()).hexdigest()
def polynomial_tests(polys):
    A=np.zeros((len(polys),max(len(z) for z in polys)),dtype=np.int64)
    for i,z in enumerate(polys):
        for j,a in enumerate(z.coeffs()):A[i,j]=residue(a)
    assert np.all(np.any(A,axis=1))
    ws=np.arange(1,DEGREE+100,dtype=np.int64)
    V=np.zeros((len(polys),len(ws)),dtype=np.int64)
    for c in A.T[::-1]:V=(V*ws+c[:,None])%P
    seq=ws[np.all(V!=0,axis=0)][:DEGREE+1];assert len(seq)==DEGREE+1
    return list(map(int,seq)),int(max(z.degree() for z in polys))
def upper_rows(prime=P):
    meta=json.loads((ROOT/'A0019-normal-vacua.json').read_bytes())['rank_five_chart']
    g,h=[[[Q(x) for x in row] for row in meta[key]] for key in ('screened_Gram','example_Gram')]
    x1=tuple(-j for j in R)
    x2=(1,0,0,0,1)
    scales=[(ip(x,x,g),ip(x,x,h)) for x in (x1,x2)]
    (a,b),(c,d)=scales;det=a*d-b*c
    assert det and a==2 and c
    slopes=[];i=1
    while len(slopes)<2*K:
        s=(2*i*i*d-2*b)/det;t=(2*a-2*c*i*i)/det
        G=[[s*x+t*y for x,y in zip(v,w)] for v,w in zip(g,h)]
        if s and t and fmpq_mat([[str(x) for x in row] for row in G]).rank()==5:slopes.append((i,s,t,G))
        i+=1
    roots=[Q(i*i) for i,_,_,_ in slopes];target=a/c
    # Weights for the negative part at target on the normalized ell_2=2 chart.
    V=fmpq_mat([[str(z**l) for z in roots] for l in range(-K,K)])
    rhs=fmpq_mat([[str(2/c*target**l if l<0 else 0)] for l in range(-K,K)])
    sol=V.solve(rhs);lambdas=[Q(str(sol[j,0])) for j in range(len(roots))]
    assert all(sum(w*z**l for w,z in zip(lambdas,roots))==(2/c*target**l if l<0 else 0) for l in range(-K,K))
    return g,h,x1,x2,scales,slopes,lambdas

def deform(G,ids,rng):
    # The two solved legs need not be the charged pair. They are chosen
    # with nonzero mutual product; the same permutation is used on all tensors.
    pair=next((i,j) for i,j in reversed(list(combinations(range(10),2))) if ip(ids[i],ids[j],G))
    perm=[i for i in range(10) if i not in pair]+list(pair);ps=[ids[i] for i in perm]
    fixed=[];dirs=[];reference=[]
    for i,p in enumerate(ps):
        ref=next(j for j in range(10) if ip(p,ps[j],G))
        n=ps[ref];reference.append(perm[ref])
        if i==9:break
        v=ip(p,n,G)
        k=[rng.randrange(-20,21) for _ in p]
        u=compact(add(k,sc(-ip(k,n,G)/v,p),sc(-ip(k,p,G)/v,n)))
        b=-ip(u,u,G)/(2*v)
        q=[qp([a,t,b*r]) for a,t,r in zip(p,u,n)]
        assert not ip(q,q,G) and ip(q,n,G)==aspoly(v)
        fixed.append(q);dirs.append(u)
    Qs=sc(-1,add(*fixed[:8]));r=fixed[8]
    denom=2*ip(Qs,r,G);mass=ip(Qs,Qs,G)
    P9=sc(mass,r);P10=add(sc(denom,Qs),sc(-1,P9))
    tops=[sc(denom,k) for k in fixed[:8]]+[P9,P10]
    assert all(not z for z in add(*tops)) and all(not ip(row,row,G) for row in tops)
    den0=denom(0);assert den0
    assert all(all(a(0)==den0*int(b) for a,b in zip(A,B)) for A,B in zip(tops,ps))
    # If a solved leg's own reference differs, its reflection denominator is P_i.n_i.
    r9=ip(P9,ids[reference[8]],G);r10=ip(P10,ids[reference[9]],G)
    den=denom**26*r9**3*r10**3
    assert den(0) and den.degree()<=140
    cuts=[]
    for k in range(2,6):
        for I in combinations(range(10),k):
            if k==5 and 0 not in I:continue
            v=add(*(tops[j] for j in I));cuts.append(ip(v,v,G))
    assert len(cuts)==501
    w,degree=polynomial_tests([denom,r9,r10]+cuts)
    # Exact rational interpolation formula, checked on a degree-288
    # numerator over a nonconstant transport denominator of the stated form.
    Z=qp([1,0,1])+qp([0,1])**DEGREE
    factor=[]
    total=Q(0)
    # Barycentric denominators are integers. Avoid repeated O(n^2) fraction products.
    prod=reduce(lambda a,b:a*b,w,1)
    for j,t in enumerate(w):
        d=reduce(lambda a,b:a*b,(z-t for z in w if z!=t),1)
        f=Q(prod,t*d)
        factor.append(f);total+=f*Q(str(Z(t)))
    assert total==Q(str(Z(0)))
    # For an actual contact, interpolate D(w)*C(w) and divide by D(0).
    samples=[residue(den(t)) for t in w];assert all(samples) and residue(den0)
    lsum=sum(residue(f)*s%P*residue(Z(t)/den(t)) for f,s,t in zip(factor,samples,w))%P
    assert lsum==residue(Z(0))
    return dict(leg_order=perm,reference=reference,transverse_directions=dirs,nodes=w,
        mass_polynomials_sha256=sha([str(z) for z in cuts]),denominator_sha256=sha(str(den)),
        denominator_at_zero=str(den(0)),denominator_degree=int(den.degree()),
        max_channel_degree=degree,unit_checks=501*len(w),nonzero_modular_nodes=P,
        lagrange_at_zero_sha256=sha([str(z) for z in factor]))
def main():
    st=perf_counter();g,h,x1,x2,scales,slopes,lam=upper_rows()
    ids=chart()[0];rows=[]
    for j,(i,s,t,G) in enumerate(slopes):
        controls()
        tries=0
        while True:
            tries+=1
            try:r=deform(G,ids,Random(19003+1000*j+tries));break
            except AssertionError:
                if tries>=5:raise
        rows.append(dict(square_root=i,s=str(s),t=str(t),negative_part_weight=str(lam[j]),attempt=tries,**r))
    print(json.dumps(dict(x1=x1,x2=x2,forms=[[str(t) for t in v] for v in scales],pole_bound=K,
       slopes=len(rows),nodes_per_slope=DEGREE+1,proper_mass_tests=sum(r['unit_checks'] for r in rows),
       elementary_single_species_upper_bound=2*len(rows)*(DEGREE+1)*231*8*2,
       rows=rows,seconds=perf_counter()-st),indent=2))
if __name__=='__main__':main()
