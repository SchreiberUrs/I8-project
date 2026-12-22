"""Exact exponential moments by FLINT differentiation/elimination.

For a polynomial P(x), sum_j A^j P^(j)(0) replaces each x^j by j! A^j.
Eliminate a whole path first and reuse its now absent variables as path markers.
No term-by-term transfer of a large FLINT polynomial into Python is needed.
"""
from A0006_mixed_form import *

def moment(P,i,marker):
    ctx=P.context();one=ctx.constant(1);out=ctx.constant(0);power=one
    while P:
        part=P.subs({i:0})
        if part:out+=part if marker is None else part*power
        P=P.derivative(i)
        if marker is not None:power*=marker
    return out

def projected(P,group):
    n=len(group);last=[i for i in range(n) if group[i]==2]
    assert len(last)>=2
    for i in last:P=moment(P,i,None)
    M=P.context().gens()
    for i,g in enumerate(group):
        if g!=2:P=moment(P,i,M[last[g]])
    return {(int(e[last[0]]),int(e[last[1]])):int(c) for e,c in P.terms()}

def factors(names,F,pivot):
    keep=[j for j in range(len(names)) if j not in pivot]
    ctx=fmpz_mpoly_ctx.get(tuple(names[j] for j in keep))
    data=defaultdict(dict)
    for exp,c in F.terms():
        i,j,k=(int(exp[t]) for t in pivot)
        assert i+j<=1 and k<=1
        data[i+2*j,k][tuple(exp[h] for h in keep)]=c
    small={(i,j):ctx.from_dict(data[i,j]) for i in range(3) for j in range(2)}
    @cache
    def block(i,p,k):
        return comb(p,k)*small[i,0]**(p-k)*small[i,1]**k
    def coeff(n,i,j,k):
        a=n-i-j
        pol=ctx.constant(0)
        for k1 in range(max(0,k-j-a),min(k,i)+1):
            for k2 in range(max(0,k-k1-a),min(k-k1,j)+1):
                pol+=block(0,a,k-k1-k2)*block(1,i,k1)*block(2,j,k2)
        return pol
    return coeff,keep

def table(n,paths=paths):
    names,F=algebra(paths);width=tuple(len(p)+1 for p in paths)
    pivot=(0,1,width[0]); coeff,keep=factors(names,F,pivot)
    group=[min(j for j in range(3) if h<sum(width[:j+1])) for h in keep]
    res=defaultdict(int);records=peak=0
    for i in range(n+1):
        for j in range(n-i+1):
            controls()
            for k in range(n+1):
                P=coeff(n,i,j,k);records+=len(P);peak=max(peak,len(P))
                if not P:continue
                weight=fac(n)//fac(n-i-j)*fac(k)
                for (aa,bb),v in projected(P,group).items():
                    res[aa+i+j,bb+k]+=weight*v
    return res,records,peak

def main(n):
    start=time.perf_counter_ns();cpu=time.process_time_ns()
    T,N,M=table(n)
    print(json.dumps(dict(power=n,records=N,peak_group=M,path_sums=len(T),
        integer_checksum=str(sum(T.values())),moments=[[a,b,str(v)] for (a,b),v in sorted(T.items())],
        wall_ns=time.perf_counter_ns()-start,cpu_ns=time.process_time_ns()-cpu,peak_RSS_bytes=memory()),indent=2))
if __name__=='__main__':main(int(sys.argv[1]) if len(sys.argv)>1 else 7)

