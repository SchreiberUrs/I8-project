"""Third segment slice to bound memory in the genuine mixed-path order-ten run."""
from A0006_mixed_form import *
def bounded(n=10,paths=paths):
    controls(); start=time.perf_counter_ns();cpu=time.process_time_ns()
    names,F=algebra(paths);wid=tuple(len(p)+1 for p in paths)
    pivot=(0,1,wid[0]); keep=[k for k in range(10) if k not in pivot]
    where=[min(j for j in range(3) if k<sum(wid[:j+1])) for k in keep]
    ctx=fmpz_mpoly_ctx.get(tuple(names[k] for k in keep))
    items=defaultdict(dict)
    for exp,c in F.terms():
        i,j,k=(exp[t] for t in pivot);assert i+j<=1
        items[i+2*j,k][tuple(exp[h] for h in keep)]=c
    small={(i,j):ctx.from_dict(items[i,j]) for i in range(3) for j in range(2)}
    @cache
    def block(i,p,k):
        return comb(p,k)*(small[i,0]**(p-k))*(small[i,1]**k)
    table=defaultdict(int);records=0;peak=0;log=[]
    facts=[fac(j) for j in range(n+1)]
    for i in range(n+1):
        for j in range(n+1-i):
            a=n-i-j
            scale=facts[n]//facts[a]
            for k in range(n+1):
                pol=ctx.constant(0)
                for k1 in range(max(0,k-j-a),min(k,i)+1):
                    for k2 in range(max(0,k-k1-a),min(k-k1,j)+1):
                        pol+=block(0,a,k-k1-k2)*block(1,i,k1)*block(2,j,k2)
                peak=max(peak,len(pol));records+=len(pol)
                val=scale*facts[k]
                for exp,c in pol.terms():
                    aa=i+j+sum(exp[:wid[0]-2]);bb=k+sum(exp[wid[0]-2:wid[0]+wid[1]-3])
                    table[aa,bb]+=int(c)*val*prod(facts[h] for h in exp)
            controls()
        log.append([i,records,memory(),time.perf_counter_ns()-start])
    if n==10:
        W=screen_poly(paths);rhs=Q(0)
        for (ea,eb),h in table.items():
            a,b,c=ea+wid[0],eb+wid[1],30-ea-eb+wid[2]
            for (s,t,v),coef in W.items():
                rhs+=h*coef*rising(a,s)*rising(b,t)*rising(c,v)*radial(47,a+s,b+t,c+v)
        rhs*=Q(840,128*fac(10)); assert rhs
    else:rhs=None
    return dict(power=n,forest_terms=len(F),records=records,path_sums=len(table),peak_group=peak,
        integer_checksum=str(sum(table.values())),pole=str(rhs),stage_log=log,
        wall_ns=time.perf_counter_ns()-start,cpu_ns=time.process_time_ns()-cpu,peak_RSS_bytes=memory())
if __name__=='__main__':print(json.dumps(bounded(int(sys.argv[1]) if len(sys.argv)>1 else 10),indent=2))
