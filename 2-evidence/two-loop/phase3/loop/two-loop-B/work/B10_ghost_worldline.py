"""Two background spinor inverse kernels and one complete three-form exchange at flux-square."""
from fractions import Fraction as Q
from functools import cache
from itertools import combinations,product
from math import comb,factorial as fac,prod
from pathlib import Path
from hashlib import sha256
from time import perf_counter
import json
from B10_ghost_sew import W,partial,contraction
from B10_angular_residue import half

D=11
@cache
def beta(a,b):
    return Q(fac(a)*fac(b),fac(1+a+b))

@cache
def fractions(m,M,n1,n2,phase):
    # x,y denote the time fraction on a shifted segment. Repeated unshifted
    # segments on an order-two arc add its exact Dirichlet density 1-x or 1-y.
    if m==0:
        kind=(0,3,-4,3,0,0)
    elif m==1:
        kind=(2,-1,-4,3,0,0)
    else:
        kind=(1,-2,1,0,0,0)
    ex=[n1,n1+int(m==2),n2,n2+int(m==0)]
    sign=1
    for j in M:
        k=kind[j]
        if not k:return Q()
        if k<0:sign=-sign
        ex[abs(k)-1]+=1
    a,b,c,d=ex
    if m==0:return sign*(-1)**phase*beta(a,b)*beta(c+phase,d)
    if m==2:return sign*beta(a+phase,b)*beta(c,d)
    return sign*sum((-1)**k*comb(phase,k)*beta(a,b+phase-k)*beta(c+k,d) for k in range(phase+1))

@cache
def radial(j):
    return Q(2)**(D-2-2*j)*half((D-1)//2-1-j)

def path_options(slots,live):
    for pairs,free in partial(slots):
        possible=tuple(k for k in free if k in live)
        for n in range(len(possible)+1):
            for M in combinations(possible,n):
                yield pairs,M,tuple(k for k in free if k not in M)

def run(m):
    rows=(tuple(range(m+1)),tuple(range(m+1,4)),(4,5))
    by_pairs=[Q() for _ in range(4)]
    top=Q(1,2**(D+1))/half((D-1)//2)
    for opt in product(*(path_options(s,s if i<2 and len(s)>1 else ()) for i,s in enumerate(rows))):
        pairs=tuple(p for a,_,_ in opt for p in a)
        M=tuple(k for _,ls,_ in opt for k in ls)
        Z=tuple(k for _,_,ls in opt for k in ls)
        nz=tuple(len(r[2]) for r in opt)
        g=tuple(len(r[0]) for r in opt)
        d0=tuple(n-x-y for n,x,y in zip((m,2-m,0),g,nz))
        fixed=top*Q((-1)**nz[1],2**(sum(g)+sum(nz)))
        for N in range((12+2*len(pairs)+len(Z))//2+1):
            power=12+2*len(pairs)+len(Z)-2*N
            # Positive Taylor powers of a zero background variance are absent.
            nf=Q()
            for n1 in range(N+1):
                n2=N-n1
                if (m==0 and n1) or (m==2 and n2):continue
                f=fractions(m,M,n1,n2,power)
                nf+=f*radial(d0[0]+n1)*radial(d0[1]+n2)/fac(n1)/fac(n2)
            if not nf:continue
            nf*=fixed*radial(d0[2])*(-1)**(N+(len(Z)+power)//2)
            denominator=prod(D+2*j for j in range((len(Z)+power)//2))
            for ang,legs in partial(Z):
                left=power-len(legs)
                if left<0 or left%2:continue
                k=left//2
                allpairs=tuple(sorted(pairs+ang))
                T=contraction(m,allpairs)
                by_pairs[len(allpairs)]+=T*nf/(denominator*2**k*fac(k))
    return by_pairs

def main():
    tick=perf_counter()
    tables={m:run(m) for m in range(3)}
    vals=[sum(tables[m]) for m in range(3)]
    assert vals[0]==vals[2]
    compare=json.loads((W/'B10-ghost-projective.json').read_bytes())
    assert vals==list(map(Q,compare['one_external_order'])),(vals,compare)
    # The four records here sort by metric contractions of the numerator. The
    # projective check sorts by centered loop Wick pairs, so only sums must agree.
    total=2*sum(vals)
    assert total==Q(compare['both_orders'])
    units=total/12**4
    dst=W/'B10-ghost-worldline.json'
    inputs=(Path(__file__),W/'B10_ghost_sew.py',W/'B10-ghost-projective.json',W/'B10_angular_residue.py')
    data=dict(by_metric_pairs={m:list(map(str,vs)) for m,vs in tables.items()},
       one_external_order=list(map(str,vals)),both_orders=str(total),four_vertex_units=str(units),
       commuting_trace_log_weight_minus_half=str(-units/2),
       units='pi/epsilon; p^2=1; unit normalized geometric C propagator and four -slash(F)/12 vertices',
       inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in inputs})
    dst.write_text(json.dumps(data,indent=2)+'\n',encoding='utf-8')
    print(vals,total,units,-units/2,round(perf_counter()-tick,3),sha256(dst.read_bytes()).hexdigest())
if __name__=='__main__':
    main()
