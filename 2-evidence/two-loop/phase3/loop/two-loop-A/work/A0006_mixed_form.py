"""Mixed paths of the actual seven-Hessian CS benchmark, parameter space.
Slice two adjacent parameters to stream the degree-ten Symanzik power. Distinct
tensor moments on path sums share a single table of integer simplex moments.
"""
from collections import Counter,defaultdict
from fractions import Fraction as Q
from functools import cache
from itertools import product
from math import comb,factorial as fac,prod
from pathlib import Path
import sys,json,time
from A0006_hard_form import screen,frame,dot,sl,nullbasis,G,EYE,np
from A0004_tensor import radial,rising
from A0006_benchmark import controls,memory
from flint import fmpz_mpoly_ctx

paths=((0,1,2),(3,4),(5,6))
def algebra(paths):
    p,dp=frame();q=[tuple(a+b for a,b in zip(k,z)) for k,z in zip(p,dp)]
    widths=[len(path)+1 for path in paths]
    names=tuple('x'+str(i) for i in range(sum(widths)));ctx=fmpz_mpoly_ctx.get(names)
    edges=ctx.gens();off=0;amount=[];sources=[];selfterm=0
    for path in paths:
        part=edges[off:off+len(path)+1];off+=len(part)
        cur=(0,)*11;tot=[0]*11
        for j,x in enumerate(part):
            selfterm+=dot(cur,cur)*x
            tot=[a+b*x for a,b in zip(tot,cur)]
            if j<len(path):cur=tuple(a+b for a,b in zip(cur,q[path[j]]))
        sources.append(tot);amount.append(sum(part))
    A,B,C=amount
    d1=[x-y for x,y in zip(sources[0],sources[2])]
    d2=[x-y for x,y in zip(sources[1],sources[2])]
    F=(A*B+A*C+B*C)*selfterm-(B+C)*dot(d1,d1)-(A+C)*dot(d2,d2)+2*C*dot(d1,d2)
    assert all(max(exp)==1 and sum(exp)==3 for exp,c in F.terms())
    return names,F

def factor_slices(names,F):
    # An adjacent massless pair on path zero never co-occurs in a two-forest term.
    ctx=fmpz_mpoly_ctx.get(names[2:]);terms=[{}, {}, {}]
    for exp,c in F.terms():
        i,j=exp[:2];assert not (i and j)
        terms[i+2*j][exp[2:]]=c
    return [ctx.from_dict(v) for v in terms]

def screen_poly(paths):
    ctx=fmpz_mpoly_ctx.get(('A','B','C'))
    A,B,C=ctx.gens()
    block=[[B+C,-C,-B],[-C,A+C,-A],[-B,-A,A+B]]
    group={i:j for j,path in enumerate(paths) for i in path}
    u=[screen(i) for i in range(7)]
    bar=sl(nullbasis(0))@sl(nullbasis(1))@(np.arange(32)%5-2)
    for i in range(5,10):bar=bar@G[i]
    chi=sl(frame()[1][-1])@sl(u[-1])@(np.arange(32)*7%13-6)
    vv=[v for v in u[:6] for _ in range(2)]+[u[-1],None]
    @cache
    def haf(mask):
        if not mask:return A**0
        b=mask&-mask;i=b.bit_length()-1
        return sum((int(bar@sl(vv[i])@chi) if vv[j] is None else dot(vv[i],vv[j]))
                   *block[group[i//2]][group[j//2]]*haf(mask^b^(1<<j))
                   for j in range(i+1,14) if mask>>j&1)
    return {tuple(map(int,e)):int(q) for e,q in haf((1<<14)-1).terms()}

def calculate(n=10,stage_report=False):
    start=time.perf_counter_ns();cpu=time.process_time_ns()
    names,F=algebra(paths);Fs=factor_slices(names,F)
    widths=tuple(len(p)+1 for p in paths)
    # Each streamed group is indexed by its two deleted exponents. Caching small
    # powers is cheaper than retaining the largest unsliced expansion.
    @cache
    def pw(i,j):return Fs[i]**j
    facts=[fac(i) for i in range(n+1)]
    table=defaultdict(int);records=0;peak_group=0;log=[]
    for i in range(n+1):
        controls()
        for j in range(n-i+1):
            a=n-i-j
            poly=pw(0,a)*pw(1,i)*pw(2,j)
            records+=len(poly);peak_group=max(peak_group,len(poly))
            mult=fac(n)//fac(a) # multinomial times i! j!
            for exp,c in poly.terms():
                aa=i+j+sum(exp[:widths[0]-2]);bb=sum(exp[widths[0]-2:sum(widths[:2])-2])
                table[aa,bb]+=int(c)*mult*prod(facts[h] for h in exp)
        log.append((i,records,memory(),time.perf_counter_ns()-start))
        if stage_report: print('stage',log[-1],file=sys.stderr,flush=True)
    assert records and table
    rhs=None
    if n==10:
        mark=screen_poly(paths);rhs=Q(0)
        for (ea,eb),h in table.items():
            a,b,c=ea+widths[0],eb+widths[1],30-ea-eb+widths[2]
            for (s,t,v),coef in mark.items():
                rhs+=h*coef*rising(a,s)*rising(b,t)*rising(c,v)*radial(47,a+s,b+t,c+v)
        rhs*=Q(840,128*fac(10))
    return dict(power=n,forest_terms=len(F),records=records,path_sums=len(table),peak_group=peak_group,
                integer_checksum=str(sum(table.values())),pole=str(rhs),stage_log=log,
                wall_ns=time.perf_counter_ns()-start,cpu_ns=time.process_time_ns()-cpu,peak_RSS_bytes=memory())
if __name__=='__main__':print(json.dumps(calculate(int(sys.argv[1]) if len(sys.argv)>1 else 10),indent=2))
