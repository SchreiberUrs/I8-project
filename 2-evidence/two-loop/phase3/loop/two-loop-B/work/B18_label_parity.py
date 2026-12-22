"""Crossed orientation traces through folded Weyl alternants and moments of (g g^-T)."""
from collections import defaultdict
from math import comb, prod
import argparse
import numpy as np
from B18_flags import cases, parts, publish, trim
from B18_characters import alternant, complete_power, cyc, eligible, folded


def centralizer(c):
    from collections import Counter
    from math import factorial
    return prod(k**a*factorial(a) for k,a in Counter(c).items())


def trace_set(n,requests,N,p):
    rank=n//2
    kind='B' if n%2==0 else 'C'
    table=cyc(N,p)
    desc={mu:alternant(sh,rank,kind) for mu,sh in requests}
    degree=max([0]+[s[0]+len(s)-1 for t in desc.values() for s,v in t if s])
    sums={mu:0 for mu,_ in requests}
    for c in parts(n):
        evens=[k//2 for k in c if k%2==0]
        odds=[k for k in c if k%2]
        sites=N**len(evens)
        ct={mu:0 for mu in sums}
        for start in range(0,sites,2048):
            q=np.arange(start,min(start+2048,sites))
            samples=[q//N**i%N for i in range(len(evens))]
            acc=[np.ones_like(q)]
            for k in range(1,degree+1):
                val=np.full_like(q,sum(t for t in odds if k%t==0))
                for d,iv in zip(evens,samples):
                    if k%d==0:
                        a=(k//d)*iv%N
                        val+=d*(table[a]+table[-a%N])
                val=(val-1 if n%2 else (-1)**k*val)%p
                acc.append(val)
            up=[acc[0]]
            for k in range(1,degree+1):
                val=sum(comb(k,j)*acc[k-2*j] for j in range((k-1)//2+1))
                if k%2==0:
                    val=val+rank*comb(k,k//2)
                up.append(val%p)
            chars=complete_power(up,p)
            for mu,sh in requests:
                ct[mu]+=int(folded(chars,sh,rank,kind).sum())%p
        den=pow((sites*centralizer(c))%p,-1,p)
        for mu,v in ct.items():
            sums[mu]=(sums[mu]+v*den)%p
    return sums


def calc():
    requests=defaultdict(list)
    for n,j,A,mu,nu in cases():
        if j or 2*A!=20 or mu!=tuple(8-x for x in mu[::-1]):
            continue
        g=(10,10,*mu,-2,-2)
        shape=trim(tuple(x-4 for x in g[:n//2]))
        requests[n].append((mu,shape))
    result={}
    # The largest absolute trace is bounded independently by the unsigned crossed
    # body dimension computed by B18_crossing. For reconstruction use this
    # exact unsigned dimension, including its S_n average, before comparing grids.
    import json
    from B18_flags import WORK,center
    book={(n,m,tuple(sh)):vals for n,m,sh,vals in json.loads((WORK/'B18-crossing.json').read_bytes())['shapes']}
    from fractions import Fraction
    for n,qs in requests.items():
        bounds={}
        for mu,sh in qs:
            key,sign=center((10,10,*mu,-2,-2))
            z=book[key]
            L=sum(Fraction(z[''.join(map(str,c[::-1]))]*(-1)**(sign*(n-len(c))),centralizer(c)) for c in parts(n))
            assert L.denominator==1
            bounds[mu]=int(L)
        previous=None
        for N in (17,19):
            p=next(eligible(N))
            assert p>2*max(bounds.values())
            vals=trace_set(n,qs,N,p)
            signed={mu:(w-p if w>p//2 else w) for mu,w in vals.items()}
            assert all(abs(a)<=bounds[mu] and (a-bounds[mu])%2==0 for mu,a in signed.items())
            if previous is not None:
                assert signed==previous
            previous=signed
        result[n]=[[list(mu),bounds[mu],v] for mu,v in sorted(previous.items())]
        print('Orientation on the label space',n,len(qs),flush=True)
    return {'rows':result,'grids':[17,19],'method':'uniform-weight constant of the Weyl alternant at the signed cosquare'}


if __name__=='__main__':
    arg=argparse.ArgumentParser()
    arg.add_argument('--verify',action='store_true')
    verify=arg.parse_args().verify
    publish('B18-label-parity.json',calc(),verify)

