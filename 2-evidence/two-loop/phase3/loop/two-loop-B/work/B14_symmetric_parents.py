"""Refine the binary-parent ceiling using permutation traces and a cyclic symmetric tester."""
from functools import lru_cache
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations
from math import comb, lcm
from pathlib import Path
from time import process_time
import argparse
import json
from B14_primary_spin import (N,BITS,TOP,ONE,ZERO,PackedInt,add,shift,combine,mul,wedge,
                              symdegree,adams,fold,pack,unpack,interrupted)
from B14_binary_parents import points

ROOT=Path(__file__).resolve().parent
AFILE=ROOT.parents[1]/'two-loop-A'/'work'/'A0019-symmetric-vacuum.json'
BIAS=PackedInt((TOP-1)//((1<<BITS)-1)*(1<<(BITS-1)))


def signed_unpack(x):
    return [a-(1<<(BITS-1)) for a in unpack(fold(x+BIAS))]


def neutral_fields(T,point):
    # Weights are (Spin(8) cyclic exponent, twice the boost exponent).
    V=[(j,0) for j in T]+[(0,0),(0,2),(0,-2)]
    def letters(items):
        h={}
        for j,q in items:
            h.setdefault(q,[0]*N)[j%N]+=1
        return h
    sym=[(a[0]+b[0],a[1]+b[1]) for i,a in enumerate(V) for b in V[i:]]
    forms=[(sum(x[0] for x in g),sum(x[1] for x in g)) for g in combinations(V,3)]
    B=letters(sym+forms)
    sw=[0]
    for x in point:
        y=x*pow(2,-1,N)%N
        sw=[j+s*y for j in sw for s in (1,-1)]
    F=letters((j+w,r+s) for j,r in V for w in sw for s in (1,-1))
    def pair(table):
        total=ZERO.copy()
        for q,ch in table.items():total=add(total,mul(ch,table[-q]))
        return total
    assert sum(map(sum,B.values()))==231 and sum(map(sum,F.values()))==352 and 0 not in F
    return B[0],pair(B),pair(F)


def single(point):
    T=[a for x in point for a in (x,-x)]
    V=T+[0,0,0]
    v=wedge(V,1)
    B=combine((1,mul(v,v)),(-1,wedge(V,2)),(1,wedge(V,3)))
    S=add(ONE,ONE)
    for x in point:
        y=x*pow(2,-1,N)%N
        S=add(shift(S,y),shift(S,-y))
    F=mul(v,S)
    weyl=ONE.copy()
    for i,x in enumerate(point):
        for y in point[:i]:
            for root in (x+y,x-y):
                weyl=[2*w-a-b for w,a,b in zip(weyl,shift(weyl,root),shift(weyl,-root))]
    def measure(ch):
        return [sum(v*weyl[(-i-j)%N] for j,v in enumerate(ch)) for i in range(N)]
    bases={'s':measure(ONE),'b':measure(B),'bb':measure(mul(B,B)),'ff':measure(mul(F,F)),
           'b2':measure(unpack(adams(B,2))),'f2':measure(unpack(adams(F,2)))}
    b0,bb0,ff0=neutral_fields(T,point)
    bases.update({'b0':measure(b0),'bb0':measure(bb0),'ff0':measure(ff0),
                  'b20':measure(unpack(adams(b0,2)))})
    h=symdegree(T,14)
    powers={a:[adams(h[j],a) for j in range(14//a+1)] for a in range(1,5)}
    conservation=[(-1)**j*PackedInt(pack(wedge(T,j))) for j in range(9)]

    @lru_cache(None)
    def denominator(cycles):
        if not cycles:return [1]+[0]*14
        a=cycles[-1];lower=denominator(cycles[:-1]);factor=powers[a]
        return [fold(sum(factor[k]*lower[j-a*k] for k in range(j//a+1))) for j in range(15)]

    @lru_cache(None)
    def shell(cycles,d):
        raw=list(denominator(cycles))
        # The m null quadrics form the permutation representation on their labels.
        for a in cycles:
            for j in range(14,2*a-1,-1):
                raw[j]-=raw[j-2*a]
        return signed_unpack(sum(a*raw[d-j] for j,a in enumerate(conservation[:d+1])))

    def value(cycles,degree,basis):
        ch=shell(tuple(sorted(cycles)),degree)
        return sum(x*y for x,y in zip(ch,bases[basis]))

    pairs=[((1,1,1,1),1),((1,1,2),2),((2,2),1)]
    full=[((1,1,1,1),1),((1,1,2),6),((2,2),3),((1,3),8),((4,),6)]
    q4=lambda degree:sum(c*value(cyc,degree,'s') for cyc,c in pairs)
    q5=sum(c*value(cyc+(1,),14,'b') for cyc,c in pairs)
    bb=sum(c*(value(cyc+(1,1),14,'bb')+value(cyc+(2,),14,'b2')) for cyc,c in full)
    ff=sum(c*(value(cyc+(1,1),13,'ff')-value(cyc+(2,),13,'f2')) for cyc,c in full)
    n5=sum(c*value(cyc+(1,),14,'b0') for cyc,c in pairs)
    nbb=sum(c*(value(cyc+(1,1),14,'bb0')+value(cyc+(2,),14,'b20')) for cyc,c in full)
    nff=sum(c*value(cyc+(1,1),13,'ff0') for cyc,c in full)
    return [q4(8),q4(14),q5,bb,ff,n5,nbb,nff]


def inverse(A):
    n=len(A)
    M=[[Q(x) for x in r]+[Q(i==j) for j in range(n)] for i,r in enumerate(A)]
    for i in range(n):
        k=next(j for j in range(i,n) if M[j][i])
        M[i],M[k]=M[k],M[i]
        v=M[i][i];M[i]=[x/v for x in M[i]]
        for j in range(n):
            if i!=j:
                v=M[j][i];M[j]=[a-v*b for a,b in zip(M[j],M[i])]
    return [r[n:] for r in M]


def det(M):
    A=[r.copy() for r in M];sign=1;prev=1;n=len(A)
    for i in range(n-1):
        k=next(j for j in range(i,n) if A[j][i])
        if k!=i:A[i],A[k]=A[k],A[i];sign=-sign
        p=A[i][i]
        for j in range(i+1,n):
            for h in range(i+1,n):
                x=p*A[j][h]-A[j][i]*A[i][h]
                assert x%prev==0
                A[j][h]=x//prev
        prev=p
    return sign*A[-1][-1]


def schmidt():
    cases=json.loads(AFILE.read_bytes())['cases']
    L=[[1,0,1,1],[0,1,1,3]]
    K=[[-1,-1,1,0],[-1,-3,0,1]]
    A=inverse(list(map(list,zip(*(L+K)))))
    scale=lcm(*(x.denominator for row in A for x in row))
    assert scale==17
    a,b,c,d=[[int(scale*x) for x in row] for row in A]
    terms=[]
    for i,j in combinations(range(4),2):
        wedge2=lambda u,v:u[i]*v[j]-u[j]*v[i]
        terms.append((wedge2(a,b),wedge2(c,d),[[wedge2(u,v) for v in (c,d)] for u in (a,b)]))
    for item,ref in zip(terms,cases[0]['six_terms']):
        assert item==(ref['two'],ref['zero'],ref['one'])
    exact=[];products=[1,1];dimension=0
    for i,(row1,row2) in enumerate(zip(cases[0]['schur_blocks'],cases[1]['schur_blocks'])):
        a,b,k,j,n,mult,r1=row1
        assert row1[:-1]==row2[:-1] and k+a+b==8 and n==k-2*j+1
        assert mult==comb(8,k)*comb(8-k,a)*(comb(k,j)-(comb(k,j-1) if j else 0))
        h=n-1
        M=[[0]*n for _ in range(n)]
        for alpha,beta,B in terms:
            pref=alpha**a*beta**b*det(B)**j
            # Expand the two transformed linear forms as ordinary integer polynomials.
            for col in range(n):
                coeff=[1]
                for vec,count in (([B[0][0],B[1][0]],h-col),([B[0][1],B[1][1]],col)):
                    for _ in range(count):
                        coeff=[u+v for u,v in zip([q*vec[0] for q in coeff]+[0],
                                                   [0]+[q*vec[1] for q in coeff])]
                for r,x in enumerate(coeff):M[r][col]+=pref*x
        number=det(M)
        assert number and number%1009==r1 and number%65537==row2[-1]
        exact.append(number)
        for ix,p in enumerate((1009,65537)):products[ix]=products[ix]*pow(number,mult,p)%p
        dimension+=n*mult
    assert len(exact)==95 and dimension==65536 and products==[43,6617]
    return {'integer_block_count':len(exact),'Schmidt_rank':dimension,'prime_rank_checks':products,
            'exact_determinants_SHA256':sha256(('\n'.join(map(str,exact))+'\n').encode()).hexdigest()}


def four_point():
    import numpy as np
    from B14_four_vacua import clifford, determinant
    eye=np.eye(10,dtype=np.int64)
    G=eye[list(range(5,10))+list(range(5))]
    C=clifford()
    u,v=eye[0],eye[5]
    k,l=eye[1],eye[6]
    pair=lambda a,b:int(a@G@b)
    def slash(p):
        return sum((int(x)*c for x,c in zip(p,C)),np.zeros_like(C[0]))
    def tau(P,A):
        M=[np.outer(p,a@G)-np.outer(a,p@G) for p,a in zip(P,A)]
        X,Y,Z,W=M
        t=lambda a:int(np.trace(a))
        return (8*(t(X@Y@Z@W)+t(X@Z@Y@W)+t(X@Z@W@Y))-
                2*(t(X@Y)*t(Z@W)+t(X@Z)*t(Y@W)+t(X@W)*t(Y@Z)))
    minor=None
    for r in (2,3,4,5,6,7,11):
        p=-(1+r)*k+r*l+eye[2]+r*(r+1)*eye[7]
        P=[k,l,p,-(k+l+p)]
        assert not np.any(sum(P)) and all(pair(z,z)==0 for z in P)
        st=[2*pair(k,z) for z in P[1:]]
        assert sum(st)==0 and all(st)
        for ix,x in enumerate(st,1):
            waves=[u if j in (0,ix) else v for j in range(4)]
            assert tau(P,waves)==4*x*x
        if r!=2:continue
        pivots={};selected=[];per=[]
        for n,wave in zip((u,u,v,v),P):
            count=0
            for row in slash(n)@slash(wave):
                z=[Q(int(x)) for x in row]
                for j in sorted(pivots):
                    c=z[j]
                    if c:z=[a-c*b for a,b in zip(z,pivots[j])]
                j=next((k for k,v in enumerate(z) if v),None)
                if j is None:continue
                q=z[j];pivots[j]=[a/q for a in z]
                selected.append(list(map(int,row)));count+=1
            per.append(count)
        assert per==[8]*4
        minor=determinant(selected)
        assert minor
    return {'conserved_creation_ranks':per,'conserved_32_square_integer_minor':minor,
            't8_on_each_like_pair':'4*s_ij^2','R4_three_components':['16*s^4','16*t^4','16*u^4'],
            'independent_four_point_seeds_by_weight':{'6':1,'12':1}}


def certificate():
    begin=process_time()
    sums=[0]*8
    for x,mult in points():
        if interrupted():raise RuntimeError('STOP or PAUSE')
        sums=[a+mult*b for a,b in zip(sums,single(x))]
    den=(N-1)*N**3
    divisors=[4,4,4,48,48,4,48,48]
    assert all(a>=0 and a%(k*den)==0 for a,k in zip(sums,divisors))
    d=[a//(k*den) for a,k in zip(sums,divisors)]
    assert d[:2]==[3,4]
    dim6=10*d[0];dim12=10*d[1]+9*d[2]+8*(d[3]+d[4])
    f=four_point()
    shells=comb(13-4-4+2,2),comb(13-4-5+2,2),comb(13-4-6+2,2)
    filtered=shells[0]+shells[1]*d[2]+shells[2]*(d[3]+d[4])
    assert filtered==5086461
    neutral=shells[0]+shells[1]*d[5]+shells[2]*(d[6]+d[7])
    assert 0<neutral<filtered and all(a>=b for a,b in zip(d[2:5],d[5:8]))
    return {'N_parent':13,'orbit_count':len(points()),'four_point_check':f,
            'dilaton_jet_pair_multiplicities':list(shells),'filtered_binary_rank_ceiling':filtered,
            'filtered_normal_neutral_binary_rank_ceiling':neutral,'neutral_5_6BB_6FF':d[5:8],
            'counts_weight6_4_weight12_4_5_6BB_6FF':d[:5],
            'permutation_group_orders':divisors,'cyclic_symmetric_tester':schmidt(),
            'weight6_parent_ceiling':dim6,'weight12_parent_ceiling':dim12,
            'binary_rank_ceiling_modulo_ambient_boundaries':dim6*dim12,
            'CPU_seconds':round(process_time()-begin,4)}


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--verify',action='store_true')
    args=parser.parse_args()
    z=certificate()
    p=ROOT/'B14-symmetric-parents.json'
    if args.verify:
        expected=json.loads(p.read_bytes())
        assert {k:v for k,v in z.items() if k!='CPU_seconds'}=={k:v for k,v in expected.items() if k!='CPU_seconds'}
        print('Symmetric parent cycles and integer 95-block rank verified.',z['CPU_seconds'],flush=True)
    else:
        p.write_bytes((json.dumps(z,indent=2,sort_keys=True)+'\n').encode())
        print(json.dumps(z),flush=True)
