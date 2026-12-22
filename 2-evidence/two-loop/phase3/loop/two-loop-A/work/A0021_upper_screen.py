"""Exact labelled Burnside graph counts with neutral flux run zeros, for A20 Laurent input slots."""
import physical_gravitino_cut
from collections import defaultdict
from functools import cache
from fractions import Fraction as Q
from itertools import product
from math import factorial,prod
from time import perf_counter
import json
from flint import fmpz_mpoly_ctx
from A0012_ordinary_species import ordinary,FP,insert,BASE
from A0013_upper_prune import automaton
from A0019_primitive_price import load,key
from A0013_angular_transfer import controls
R=fmpz_mpoly_ctx.get(('neutral','active_form','active_metric','insertions'))
I=R.constant(1);O=R.constant(0)
def valid(z):
    return z[0]<=9 and sum(z[1:3])<=2 and sum(z[:3])<=10
def trunc(z):return R.from_dict({e:v for e,v in z.terms() if valid(e)})
def mul(*ps):
    z=I
    for p in ps:z=trunc(z*p)
    return z
@cache
def V(s,kind):
    entries={}
    for n,c,h in product(range(10),range(3),range(3)):
        d=(n,c,h);x=(h,c+n,0);ins=int(len(s)==2)
        if not valid(d) or ins and not sum(d):continue
        if not (ordinary(s,x) if kind=='P' else FP(s[0],s[1],insert(s[2:],x))):continue
        entries[d+(ins,)]=BASE**sum(d)//prod(map(factorial,d))
    return R.from_dict(entries)
def getpaths(spec,fam,step,cap=None):
    out=[]
    for a in spec:
        controls();resolved={k:O for k in spec};state={(a,'',0):I}
        for _ in range(11):
            fresh={}
            for (b,run,used),z in state.items():
                resolved[b]+=z
                if _==10:continue
                for c in spec:
                    v=V(b+c,fam);coeff=v.to_dict().get((1,0,0,1),0)
                    single=R.term(coeff=coeff,exp_vec=(1,0,0,1)) if coeff else O
                    paircoef=v.to_dict().get((2,0,0,1),0)
                    pair=R.term(coeff=paircoef,exp_vec=(2,0,0,1)) if cap is not None and paircoef else O
                    for part,amount in ((single,1),(pair,2),(v-single-pair,0)):
                        passive=amount==1
                        newused=(used+amount if amount else 0) if cap is not None else 0
                        if cap is not None and newused>cap:continue
                        if not part:continue
                        result=step(run,b,c,passive)
                        if result is None:continue
                        word=(c,result[0],newused);w=mul(z,part)
                        if w:fresh[word]=fresh.get(word,O)+w
            state=fresh
            if not state:break
        out.append([resolved[b] for b in spec])
    return out
def contract(tops,paths,kind):
    A=tops
    for i,v in enumerate(paths):
        controls();A={k:trunc(sum((A[(*k[:i],j,*k[i+1:])]*v[j][k[i]] for j in range(len(v))),O)) for k in tops}
    return trunc(sum((A[k]*tops[k if kind=='P' else (k[0],k[2],k[1])] for k in tops),O))
def census(step,sharp=False):
    p='HCS';g='vw';P=getpaths(p,'P',step,4 if sharp else None);F=getpaths(g,'F',step,2 if sharp else None)
    c={k:V(''.join(p[j] for j in k),'P') for k in product(range(3),repeat=3)}
    h={(i,a,b):V(g[a]+g[b]+p[i],'F') for i,a,b in product(range(3),range(2),range(2))}
    base=contract(c,[P]*3,'P');ghost=contract(h,[P,list(zip(*F)),F],'F')
    const=lambda q:q.to_dict().get((0,0,0,0),0)
    trans=cycle=rev=both=crev=fg=O
    for a,b,c in product(p,repeat=3):
        trans+=mul(V(a+a+b,'P'),P[p.index(b)][p.index(c)],V(a+a+c,'P'))
        if const(V(a+b+c,'P')):rev+=mul(*(I+V(s+s,'P') for s in (a,b,c)))
    for a in p:
        cycle+=mul(V(a*3,'P'),V(a*3,'P'));crev+=const(V(a*3,'P'))
        for b in p:
            if const(V(a+a+b,'P')):both+=I+V(b+b,'P')
        for b in g:
            if const(V(b+b+a,'F')):fg+=I+V(a+a,'P')
    raw=P[1][1]-I;pal=V('CC','P');den=raw+pal
    return [(base+3*trans+2*cycle+rev+3*both+2*crev-18*den,12),(ghost+fg-den,2),(den,2)]
def unpack(polys,graded=False):
    res={}
    for i,(p,order) in enumerate(polys):
        for pow,z in p.terms():
            n,c,h,e=map(int,pow);v=Q(int(z)*prod(map(factorial,(n,c,h))),order*BASE**(n+c+h))
            assert v.denominator==1 and v>=0
            k=(n,c,h,e+3) if graded else (n,c,h);res.setdefault(k,[0,0,0])[i]+=int(v)
    return res
def main():
    st=perf_counter();controls()
    src=load('A0021-neutral')
    words=tuple(src['forbidden']+['S'*7,'wwww'])
    old=unpack(census(automaton(())));new=unpack(census(automaton(words)))
    orbit=load('A0021-orbits')['units'];rates=load('A0012-price')['rates_by_even_bin'];grp=load('A0012-grouped-price')['grouped_rate']
    data={}
    for k,before in old.items():
        n,c,h=k;t=key((h,n+c,0))
        if t not in orbit:continue
        assert before==orbit[t]['orbits'],(k,before,orbit[t]['orbits'])
        after=new.get(k,[0,0,0]);assert all(a<=b for a,b in zip(after,before)),(k,before,after)
        v=sum(k);b=str(max(4,v+v%2));rate=rates[b]+[grp[b]]
        data[key(k)]=dict(local=t,before=before,after=after,price=sum(a*x for a,x in zip(after,rate)),old=orbit[t]['seconds'])
    print(json.dumps(dict(order='neutral C, arbitrary C, arbitrary H. All fixed external labels retained.',forbidden=words,data=data,seconds=perf_counter()-st),indent=2))
if __name__=='__main__':main()

