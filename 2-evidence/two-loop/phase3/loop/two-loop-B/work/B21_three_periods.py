"""Exact two-normal tensor moments of a scalar short bubble followed by a general shifted triangle."""
import argparse
from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import combinations,product
from math import comb,factorial as fac,prod,lcm
from B21_common import WORK,controls,record,timing,perf_counter,json
from B21_integrate import SHORT,half_gamma,dfact
from B21_polynomial import PAIRS

DUAL=(5,6,7,8,9,0,1,2,3,4,10)
TAN={0,1,3,5,6,8}
def dot(v,w):return sum(v[i]*w[k] for i,k in enumerate(DUAL))


@cache
def simplex_terms(h,b,c):
    q=7+h;C=SHORT*F((-1)**q,2**(h+1)*fac(q))
    norm=half_gamma(-4)*half_gamma(2*q+b+c-2)
    terms={}
    for r in range(q+1):
        for s in range(q-r+1):
            t=q-r-s
            numer=half_gamma(r+s-4)*fac(r+t+b)*fac(s+t+c)*fac(q)
            terms[r,s,t]=C*numer/(norm*fac(r)*fac(s)*fac(t))
    return terms


def simplex(h,b,c,A,B,U):
    return sum(v*A**i*B**j*U**k for (i,j,k),v in simplex_terms(h,b,c).items())


def sphere(h,b,c,A,B,U):
    d=2*h+b+c;w=F(A+B-U,2)
    @cache
    def pairs(i,j):
        if i+j==0:return 1
        if (i+j)%2:return 0
        if i==0:return dfact(j-1)*B**(j//2)
        u=(i-1)*A*pairs(i-2,j) if i>=2 else 0
        return u+(j*w*pairs(i-1,j-1) if j else 0)
    out=F()
    for a in range(b,15+d):
        for j in range((14+d-a)//2+1):
            for m in range((14+d-a-2*j)//2+1):
                e=14+d-a-2*j-2*m
                if e<c:continue
                n=(d+a+e)//2
                value=F((-1)**(a+e+j+m)*2**(a+e)*comb(a+j,j)*comb(e+m,m)*A**j*B**m,
                        prod(11+2*t for t in range(n)))
                v=fac(a)//fac(a-b)*(fac(e)//fac(e-c))*pairs(a-b,e-c)
                out+=value*v
    return (-1)**(b+c)*SHORT*out/(2*half_gamma(5))


def parameters(p,P):
    A=dot(p,p);B=dot(P,P);q=[x-y for x,y in zip(p,P)];return A,B,dot(q,q)


@cache
def pattern(slots):
    # Under the two Cartans every surviving contraction has two more e4 than e9 indices.
    # To fourth order in k, projection of two Wick pairs is h_+ G + G h_+,
    # where h_+=e4 e4 and G=eta-(e4 e9+e9 e4)/4-(e10 e10)/2.
    ids=tuple(i for i,s in slots)
    if ids.count(4)-ids.count(9)!=2 or ids.count(2)!=ids.count(7):return ()
    out=Counter()
    for x,y in combinations(range(len(slots)),2):
        if ids[x]!=4 or ids[y]!=4:continue
        rem=tuple(v for i,v in enumerate(slots) if i not in (x,y))
        if all(a in TAN for a,s in rem):out[1,tuple(sorted(rem))]+=4
        for j,k in combinations(range(len(rem)),2):
            a,s=rem[j];b,t=rem[k]
            if DUAL[a]!=b:continue
            left=tuple(v for i,v in enumerate(rem) if i not in (j,k))
            if all(z in TAN for z,s in left):
                g=3 if a in (4,9) else 2 if a==10 else 4
                out[2,tuple(sorted(left))]+=g
    return tuple((h,s,n) for (h,s),n in out.items())


@cache
def raw_maps(mode):
    rows={}
    if mode=='M':
        for a,ab in enumerate(PAIRS):
            for b,cd in enumerate(PAIRS):
                for j in range(11):
                    p=pattern(((ab[0],0),(ab[1],0),(cd[0],1),(cd[1],1),(j,2)))
                    if p:rows[(a*66+b)*11+j]=p
    elif mode=='C':
        for a,b,c,j in product(range(11),repeat=4):
            p=pattern(((a,0),(b,1),(c,0),(j,2)))
            if p:rows[((a*11+b)*11+c)*11+j]=p
    elif mode in ('K','Z'):
        for i,ab in enumerate(PAIRS):
            for a in range(11):
                for b in range(11):
                    if mode=='Z':
                        p=pattern(((ab[0],0),(ab[1],0),(a,2),(b,1)))
                        if p:rows[(i*11+a)*11+b]=p
                    else:
                        for c in range(11):
                            p=pattern(((ab[0],0),(ab[1],0),(a,2),(b,2),(c,1)))
                            if p:rows[((i*11+a)*11+b)*11+c]=p
    else:raise ValueError(mode)
    return rows


PKEYS=tuple(sorted({(h,b,c) for h,degree in [(1,3),(2,1)] for b in range(degree+1) for c in range(degree-b+1)}))
CDEN=lcm(*(v.denominator for h,b,c in PKEYS for v in simplex_terms(h,b,c).values()))
TINT={key:[(i,j,k,int(v*CDEN)) for (i,j,k),v in simplex_terms(*key).items()] for key in PKEYS}


def weights(p,P,mode):
    A,B,U=parameters(p,P)
    ap,bp,up=([s**i for i in range(10)] for s in (A,B,U))
    period={key:sum(v*ap[i]*bp[j]*up[k] for i,j,k,v in ls) for key,ls in TINT.items()}
    @cache
    def mean(h,slots):
        vals={(0,0):1}
        for i,s in slots:
            coef=(0,P[i],p[i])[s];new=Counter()
            for (b,c),v in vals.items():
                if coef:new[b,c]+=coef*v
                if p[i]:new[b+1,c]-=p[i]*v
                if P[i]:new[b,c+1]-=P[i]*v
            vals=new
        return sum(v*period[h,b,c] for (b,c),v in vals.items())
    return {key:sum(z*mean(h,ss) for h,ss,z in pat) for key,pat in raw_maps(mode).items()},4*CDEN


def main(verify):
    tic=perf_counter();runs=[]
    for A,B,U in ((0,3450,0),(700,-950,1500),(-25,45,-79),(0,0,65)):
        controls()
        for h,b,c in PKEYS:
            v=simplex(h,b,c,A,B,U);ind=sphere(h,b,c,A,B,U);assert v==ind,(h,b,c,A,B,U,v,ind)
            runs.append([h,b,c,A,B,U,str(v)])
    # Replay the independent full polynomial and old two-CS Maxwell integration in the signed scalar reduction.
    from B21_polynomial import COEF,rows,DENS
    import gzip
    doc=json.loads((WORK/'B21-site.json').read_bytes());ps=doc['momenta'][-2:];P=tuple(map(sum,zip(*ps)))
    poly=rows(gzip.decompress(COEF.read_bytes()));den=int(gzip.decompress(DENS.read_bytes()).splitlines()[0])
    cc=[]
    for o,p in enumerate(ps):
        wt,div=weights(tuple(p),P,'M')
        val=sum(v*wt.get((a*66+b)*11+j,0) for t,i,a,b,j,v in poly if t==0 and i==o)
        cc.append(F((-1)**o*(-1280)*val,3*81*div*den))
    archive=json.loads((WORK/'B21-grouped-timing.json').read_bytes())
    assert cc==list(map(F,archive['signed_orbits_over_pi'])),(cc,archive['signed_orbits_over_pi'])
    result=dict(simplex_vs_independent_radial=runs,period_keys=PKEYS,universal_denominator=str(CDEN),
        Maxwell_weighted_coordinate_monomials=len(raw_maps('M')),CS_weighted_coordinate_monomials=len(raw_maps('C')),
        independent_full_seven_mark_Maxwell_orbits_over_pi=list(map(str,cc)),
        definition='For three long-line denominators the finite two-normal discrepancy is obtained from the strict overall pole with one weighted normal Wick pair, or with h_+ G + G h_+ for two pairs. F=m1*x0*x1+m2*x0*x2+m12*x1*x2. The test varies all three masses and reproduces the independent 11-coordinate two-spin-order Maxwell polynomial at the measured rank-six site.')
    print(record('three-periods',result,verify),len(raw_maps('M')),len(raw_maps('C')),flush=True)
    timing('three-periods',dict(wall_seconds=perf_counter()-tic),verify)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--verify',action='store_true');main(p.parse_args().verify)
