"""Complete Gaussian two-mean sector of the benchmark's selected 14 screen
slots, retaining all 91 placements before zero tests. The other CJS numerator
structures and the projected anomaly are separate. Conventions as in A0006.
"""
from A0007_horner import *
from A0007_horner import evaluate_parts
from A0006_primitive_cost import external_waves,np,sl,nullbasis,G,dot
from A0006_seven_markings import vec

def numerator(edge):
    big=edge[0].context();A,B,C=big.gens()[:3];Z=big.constant(0);O=big.constant(1)
    U=A*B+B*C+C*A
    cov=[[B+C,-C,-B],[-C,A+C,-A],[-B,-A,A+B]]
    p,_,_,u,_=external_waves()
    bar=sl(nullbasis(0))@sl(nullbasis(1))@(np.arange(32)%5-2)
    for j in range(5,10):bar=bar@G[j]
    chi=sl(vec({10:-1}))@sl(u[6])@(np.arange(32)*7%13-6)
    R=tuple(int(bar@g@chi) for g in G)
    pr=[w for w in u[:6] for _ in range(2)]+[u[6],R]
    group={i:g for g,path in enumerate(ROUTE) for i in path}
    before={i:tuple(sum(p[k][a] for k in path[:j]) for a in range(11))
            for path in ROUTE for j,i in enumerate(path)}
    covdict=fmpz_mpoly_ctx.get(('A','B','C'));q=covdict.gens()
    cv=[[q[1]+q[2],-q[2],-q[1]],[-q[2],q[0]+q[2],-q[0]],[-q[1],-q[0],q[0]+q[1]]]
    @cache
    def haf(m):
        if not m:return covdict.constant(1)
        b=m&-m;i=b.bit_length()-1
        return sum((int(dot(pr[i],pr[j]))*cv[group[i//2]][group[j//2]]*haf(m^b^(1<<j))
             for j in range(i+1,14) if m>>j&1),covdict.constant(0))
    e=[];s=[]
    for i,v in enumerate(pr):
        off=0;z=Z;g=group[i//2]
        for a,path in enumerate(ROUTE):
            val=0
            for j in range(len(path)+1):
                z-=cov[g][a]*edge[off+j]*val
                if j<len(path):val+=int(dot(v,p[path[j]]))
            off+=1+len(path)
        e.append(U*int(dot(v,before[i//2])));s.append(z)
    num=[Z,Z,Z];counts=[0,0,0];total=0
    for i,j in combinations(range(14),2):
        W=haf(((1<<14)-1)^(1<<i)^(1<<j)).compose(A,B,C)
        if not W:continue
        if W*(e[i]+s[i])*(e[j]+s[j]):total+=1
        for k,H in enumerate((e[i]*e[j],e[i]*s[j]+s[i]*e[j],s[i]*s[j])):
            if H:counts[k]+=1;num[k]+=W*H
    known,slots=screen3()
    assert counts[0]==slots and num[0]==U**2*covdict.from_dict(known).compose(A,B,C)
    return num,counts,total

def split_ordered(P,ctx):
    n=len(ctx.gens());data=defaultdict(dict)
    for e,c in P.terms():data[tuple(e[n:])][tuple(e[:n])]=c
    return {key:ctx.from_dict(v) for key,v in data.items()}
def main():
    controls();start=time.perf_counter_ns();cpu=time.process_time_ns()
    ctx,edge,ints,chains,d=chart(ROUTE,(0,1,4))
    _,(X,V),scale=forest();xp=split(X,edge,ctx,d);F=V.compose(*edge)
    num,counts,total=numerator(edge);prefix=-Q(840*9,64*fac(9)*scale[0]**8*scale[1])
    data=[];old=Q(json.loads(Path(__file__).with_name('A0006-primitive-cost.json').read_bytes())['period'])
    for section,P in zip(('explicit','cross','square','combined'),num+[sum(num,edge[0].context().constant(0))]):
        controls();a=time.process_time_ns();b=time.perf_counter_ns();vp=split_ordered(F*P,ctx)
        T,stage=evaluate_parts(xp,vp,ctx,ints,chains,ROUTE,d,8,37,b)
        val=prefix*sum(z*radial(47,i+4,j+3,37-i-j+3) for (i,j),z in T.items())
        assert val
        if section=='explicit':assert val==old
        if section=='combined':assert val==sum(Q(row['value']) for row in data)
        data.append(dict(section=section,value=str(val),rows=len(T),beta=len(vp),ordered_terms=len(P),
                    cpu_ns=time.process_time_ns()-a,wall_ns=time.perf_counter_ns()-b,peak_RSS_bytes=memory(),stage=stage))
    print(json.dumps(dict(tested_pairs=91,nonzero_per_sector=counts,nonzero_combined_pairs=total,
        sectors=data,cpu_ns=time.process_time_ns()-cpu,wall_ns=time.perf_counter_ns()-start,peak_RSS_bytes=memory()),indent=2))
if __name__=='__main__':main()
