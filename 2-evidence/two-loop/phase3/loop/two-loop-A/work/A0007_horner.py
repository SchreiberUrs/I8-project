"""Contract the topology-only simplex moments with sparse forest symbols by Horner.
The same moment tensors work for all longitudinal momenta, all transverse Gram
coefficients and all probe polarizations at a fixed interval pattern.
"""
from A0007_interval_master import *

@cache
def master(groups,d,n,betas):
    D=prod(fac(n+max(sum(b) for b in betas)+len(g)) for g in groups)
    table={}
    for a in multi(d,n):
        m=fac(n)//(fac(n-sum(a))*prod(fac(k) for k in a))
        row=[]
        for b in betas:
            den=simplex(groups,tuple(i+j for i,j in zip(a,b)))
            v,r=divmod(D,den);assert not r;row.append(v*m)
        table[a]=row
    return D,table

def solve(X,V,route=ROUTE,active=(0,1,4),n=8):
    controls();start=time.perf_counter_ns();ctx,edge,ints,chains,d=chart(route,active)
    xp=split(X,edge,ctx,d);vp=split(V,edge,ctx,d);O=ctx.constant(1);Z=ctx.constant(0)
    return evaluate_parts(xp,vp,ctx,ints,chains,route,d,n,3*n+int(V.total_degree()),start)

def evaluate_parts(xp,vp,ctx,ints,chains,route,d,n,degree,start):
    O=ctx.constant(1);Z=ctx.constant(0)
    assert all(sum(e)<=1 for e in xp) and vp
    groups=tuple(g for g,h in ints);gaps=tuple(h for g,h in ints)
    origin=(0,)*d;B=[xp.get(origin,Z)]
    for j in range(d):
        q=next(h for g,h in ints if j in g)
        B.append(xp.get(tuple(int(i==j) for i in range(d)),Z)*q)
    beta=tuple(sorted(vp))
    D,H=master(groups,d,n,beta)
    W=[vp[e]*prod((h**sum(e[i] for i in g) for g,h in ints),start=O) for e in beta]
    measure=prod((h**len(g) for g,h in ints),start=O)
    mid=time.perf_counter_ns();num=0
    # A homogeneous Horner evaluation. The outer symbols are sparse, and only
    # the final symbol is raised to powers. Each root multiplication is shared
    # by all its descendants and by every transverse insertion term.
    order=sorted(range(d+1),key=lambda j:-len(B[j]))
    last=B[order[-1]];powers=[last**i for i in range(n+1)];prefix=[0]*(d+1)
    def fold(j,r):
        nonlocal num
        k=order[j]
        if j==d:
            prefix[k]=r
            if not powers[r]:return Z
            row=H[tuple(prefix[1:])];num+=1
            return powers[r]*sum((w*h for w,h in zip(W,row)),Z)
        ret=Z
        for i in range(r,-1,-1):
            prefix[k]=i
            sub=fold(j+1,r-i)
            ret=ret*B[k]+sub
        return ret
    P=fold(0,n)*measure
    t=time.perf_counter_ns();T=finish(P,D,chains,ctx,route,n,degree)
    return T,dict(prepare_ns=mid-start,contractions_ns=t-mid,integration_ns=time.perf_counter_ns()-t,
                  open_polynomial_terms=len(P),universal_rows=num,active_indices=7-d)
def run():
    start=time.perf_counter_ns();cpu=time.process_time_ns()
    _,(X,V),D=forest();W,pairs=screen3();T,stage=solve(X,V)
    val=period(T,D,W)
    old=json.loads(Path(__file__).with_name('A0006-primitive-cost.json').read_bytes())
    ref=json.loads(Path(__file__).with_name('A0007-interval-master.json').read_bytes())
    assert val==Q(old['period']) and T=={(a,b):int(v) for a,b,v in ref['path_moments']}
    print(json.dumps(dict(period=str(val),stage=stage,identical_open_moments=len(T),
          cpu_ns=time.process_time_ns()-cpu,wall_ns=time.perf_counter_ns()-start,peak_RSS_bytes=memory()),indent=2))
if __name__=='__main__':run()

