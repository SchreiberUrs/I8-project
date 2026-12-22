"""Open path-moment tensor in ordered insertion times. All arithmetic is exact.
Integrate the inactive insertion intervals by a universal simplex moment before
raising the remaining open path polynomial to the external Taylor order.
"""
from collections import defaultdict
from functools import cache
from fractions import Fraction as Q
from itertools import combinations
from math import factorial as fac,prod
from pathlib import Path
import json,time
from A0006_primitive_cost import forest,screen3,radial,rising,fmpz_mpoly_ctx
from A0006_benchmark import controls,memory

ROUTE=((0,1,2),(3,4),(5,6))
def multi(d,n):
    if not d:yield ();return
    for i in range(n+1):
        for j in multi(d-1,n-i):yield (i,)+j

def chart(route,active):
    act=tuple(i for row in route for i in row if i in active)
    off=tuple(i for row in route for i in row if i not in active)
    labels=('A','B','C')+tuple('t'+str(i) for i in act)
    rest=tuple('u'+str(i) for i in off)
    ctx=fmpz_mpoly_ctx.get(labels+rest);out=fmpz_mpoly_ctx.get(labels)
    G=ctx.gens();H=out.gens()
    edge=[];intervals=[];chains=[]
    for g,row in enumerate(route):
        left=ctx.constant(0);left_small=out.constant(0);coords=[];gap=[];chain=[]
        for i in row:
            if i in act:
                k=3+act.index(i)
                if gap:intervals.append((tuple(gap),H[k]-left_small))
                gap=[];left=G[k];left_small=H[k];coords.append(left);chain.append(k)
            else:
                j=off.index(i);gap.append(j);coords.append(left+G[len(labels)+j])
        if gap:intervals.append((tuple(gap),H[g]-left_small))
        before=[ctx.constant(0)]+coords;after=coords+[G[g]]
        edge.extend(b-a for a,b in zip(before,after));chains.append(tuple(chain))
    return out,edge,intervals,chains,len(off)

def split(f,edge,ctx,d):
    P=f.compose(*edge);data=defaultdict(dict);n=len(ctx.gens())
    for e,c in P.terms():data[tuple(e[n:])][tuple(e[:n])]=c
    return {key:ctx.from_dict(v) for key,v in data.items()}

@cache
def simplex(groups,e):
    """Integral of a monomial on each ordered unit interval."""
    den=1
    for g in groups:
        s=0
        for j in g:
            s+=1+e[j];den*=s
    return den

def finish(P,D,chains,ctx,route,n,total_edge_degree=None):
    names=list(ctx.names());remaining=names.copy()
    for g,seq in enumerate(chains):
        for i,j in zip(seq,seq[1:]+(g,)):
            src,dst=names[i],names[j]
            d,P=P.integral(src);D*=int(d)
            remaining.remove(src);target=fmpz_mpoly_ctx.get(tuple(remaining))
            mapping={a:(dst if a==src else a) for a in P.context().names()}
            P=P.project_to_context(target,mapping)
    out={}
    for e,c in P.terms():
        assert not any(e[3:]);E=tuple(int(a) for a in e[:3])
        w=tuple(s-len(p) for s,p in zip(E,route))
        assert min(w)>=0 and sum(w)==(3*(n+1) if total_edge_degree is None else total_edge_degree)
        z=int(c)*prod(fac(s) for s in E)
        q,r=divmod(z,D);assert not r
        out[w[:2]]=q
    return out

def integrate(X,V,route=ROUTE,active=(0,1,4),n=8):
    controls();start=time.perf_counter_ns()
    ctx,edge,ints,chains,d=chart(route,active)
    xp=split(X,edge,ctx,d);vp=split(V,edge,ctx,d)
    assert all(sum(e)<=1 for e in xp) and all(sum(e)<=2 for e in vp)
    groups=tuple(g for g,h in ints);gaps=tuple(h for g,h in ints)
    one=ctx.constant(1);zero=ctx.constant(0);origin=(0,)*d
    @cache
    def gap_power(k,i):return gaps[k]**i
    @cache
    def power(j,i):
        e=tuple(int(k==j) for k in range(d)) if j<d else origin
        return xp.get(e,zero)**i
    def gap_mon(e,measure=False):
        return prod((gap_power(k,sum(e[j] for j in g)+(len(g) if measure else 0)) for k,g in enumerate(groups)),start=one)
    # A group denominator is a product of strictly increasing positive integers
    # at most n+2+group size; its factorial is a common integer multiple.
    D=prod(fac(n+2+len(g)) for g in groups)
    Vbasis={b:v*gap_mon(b) for b,v in vp.items()}
    P=zero;nonzero=0;mid=time.perf_counter_ns();max_local=0
    for a in multi(d,n):
        deg=n-sum(a)
        mult=fac(n)//(fac(deg)*prod(fac(k) for k in a))
        p=power(d,deg)*prod((power(j,k) for j,k in enumerate(a) if k),start=one)
        if not p:continue
        v=zero
        for b,vb in Vbasis.items():
            e=tuple(i+j for i,j in zip(a,b));den=simplex(groups,e)
            div,rem=divmod(D,den);assert not rem
            v+=div*vb
        if not v:continue
        P+=mult*p*v*gap_mon(a,True);nonzero+=1;max_local=max(max_local,len(p))
    t=time.perf_counter_ns();stages=dict(coordinate_ns=mid-start,contractions_ns=t-mid,
             open_polynomial_terms=len(P),inactive_indices=d,active_indices=7-d,
             interpolants=nonzero,largest_power_chunk=max_local)
    T=finish(P,D,chains,ctx,route,n)
    stages['integration_ns']=time.perf_counter_ns()-t
    return T,stages

def period(T,scale,W,route=ROUTE):
    v=Q(0)
    for (a,b),z in T.items():
        c=27-a-b
        a+=1+len(route[0]);b+=1+len(route[1]);c+=1+len(route[2])
        for (i,j,k),coef in W.items():
            v+=z*coef*rising(a,i)*rising(b,j)*rising(c,k)*radial(43,a+i,b+j,c+k)
    return -Q(840*9,64*fac(9)*scale[0]**8*scale[1])*v

def benchmark():
    controls();start=time.perf_counter_ns();cpu=time.process_time_ns()
    _,(X,V),D=forest();W,pairs=screen3();T,stage=integrate(X,V)
    val=period(T,D,W)
    old=json.loads(Path(__file__).with_name('A0006-primitive-cost.json').read_bytes())
    assert str(val)==old['period'] and len(T)==old['path_sums']
    return dict(period=str(val),old_cpu_ns=old['cpu_ns'],old_wall_ns=old['wall_ns'],
                nonzero_pairs=pairs,stage=stage,path_moments=[[a,b,str(v)] for (a,b),v in sorted(T.items())],
                cpu_ns=time.process_time_ns()-cpu,wall_ns=time.perf_counter_ns()-start,peak_RSS_bytes=memory())
if __name__=='__main__':print(json.dumps(benchmark(),indent=2))

