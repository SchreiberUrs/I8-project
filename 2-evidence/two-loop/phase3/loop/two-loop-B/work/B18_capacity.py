"""Independent horizontal, crossed label and spin capacity ledger by valence and jet."""
from collections import Counter
from functools import cache
from fractions import Fraction
from math import factorial
import argparse
import json

from B18_flags import WORK, cases, center, parts, publish, terms
from B18_characters import exact_det
from B18_label_parity import centralizer


@cache
def standard_complete(c,d):
    # Multiply symmetric powers of the individual permutation cycles, then
    # take out the invariant line. The empty spectator set has no momenta.
    h=[1]+[0]*d
    if not c:
        return h
    for k in c:
        for j in range(k,d+1):
            h[j]+=h[j-k]
    return [h[0]]+[h[i]-h[i-1] for i in range(1,len(h))]


@cache
def label_skew(shape,smaller,c):
    if not shape:
        return 1
    if not c:
        return int(shape==smaller)
    l=len(shape)
    inside=smaller+(0,)*(l-len(smaller))
    h=standard_complete(c,shape[0]+l)
    return exact_det([[h[d] if d>=0 else 0 for j in range(l)
                       for d in [shape[i]-inside[j]-i+j]] for i in range(l)])


def values(name):
    return json.loads((WORK/name).read_bytes())


def compute(angular=False):
    marks={(tuple(mu),tuple(nu)):rest for mu,nu,*rest in
           values('B18-eight-characters.json' if angular else 'B18-nine-characters.json')['rows']}
    crossing={(n,m,tuple(s)):{tuple(sorted(map(int,k),reverse=True)):v for k,v in tab.items()}
              for n,m,s,tab in values('B18-crossing.json')['shapes']}
    label_parity={(int(n),tuple(mu)):(L,v) for n,rows in values('B18-label-parity.json')['rows'].items()
                  for mu,L,v in rows}
    @cache
    def horizontal(key,sign,theta,alpha):
        n=key[0]
        val=sum(factorial(n)//centralizer(c)*v*label_skew(theta,alpha,c)*
                (-1)**(sign*(n-len(c))) for c,v in crossing[key].items())
        assert val>=0 and val%factorial(n)==0
        return val//factorial(n)
    @cache
    def fixed_four(key,sign,nu):
        n=key[0]
        table=crossing[key]
        value=Fraction(0)
        for h in parts(4):
            for soft in parts(n-4):
                c=tuple(sorted(h+soft,reverse=True))
                value+=Fraction(label_skew(nu,(),soft)*table[c]*(-1)**(sign*(n-len(c))),
                                centralizer(h)*centralizer(soft))
        assert value.denominator==1 and value>=0
        return int(value)
    jets={n:[0]*13 for n in range(4,10)}
    raw_fallback={n:[0]*13 for n in range(4,10)}
    before_twining={n:[0]*13 for n in range(4,10)}
    tally=Counter()
    records=[]
    for n,j,A,mu,nu in cases():
        B=20-j-A
        key,sign=center((B,B,*mu,8-A,8-A))
        crossed=horizontal(key,sign,nu,())
        narrow=fixed_four(key,sign,nu)
        uncut=min(crossed,narrow)
        label=uncut
        if j:
            term_sum=sum(coeff*horizontal(k,s,rect,alpha) for k,s,rect,alpha,coeff in terms(n,j,A,mu,nu))
            label=min(label,term_sum)
        info=marks[mu,nu]
        multiplicity=info[2]
        count=label*multiplicity
        raw_fallback[n][j]+=uncut*multiplicity
        before_twining[n][j]+=count
        if A==B and mu==tuple(8-x for x in mu[::-1]) and not angular:
            tr=info[5]
            count=label*((multiplicity+tr)//2)
            if not j:
                L,t=label_parity[n,mu]
                assert L==label
                count=min(count,(label*multiplicity+abs(t)*tr)//2)
        jets[n][j]+=count
        if label:
            tally[n]+=1
        if count:
            records.append([n,j,A,list(mu),list(nu),crossed,narrow,label,multiplicity,count])
    totals={n:sum(v) for n,v in jets.items()}
    # A separate five-point theorem gives seven absolute first-order directions.
    cap={**totals}
    if not angular:
        cap[5]=min(cap[5],7)
    return {'jets':jets,'flag_totals':totals,'capacities':cap,'charged_support':sum(cap.values())+int(not angular),
            'before_four_orientation':before_twining,'before_horizontal_and_orientation':raw_fallback,
            'nonzero_label_sectors':dict(tally),'positive_sectors':records}


if __name__=='__main__':
    args=argparse.ArgumentParser()
    args.add_argument('--verify',action='store_true')
    args.add_argument('--angular',action='store_true')
    a=args.parse_args()
    result=compute(a.angular)
    publish('B18-capacity-eight.json' if a.angular else 'B18-capacity-nine.json', result, a.verify)
    print(result['capacities'],result['charged_support'],'all flags and labels',flush=True)

