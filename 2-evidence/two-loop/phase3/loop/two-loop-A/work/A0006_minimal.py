"""Search actual Cartesian projective-line probes for a cheaper physical row.
All pairings/column eliminations are rational. No untested diagram is assigned a zero.
"""
from A0006_trace_prune import *
from collections import defaultdict
from itertools import combinations
def small(v):
    x=canonical(v);return tuple(x)
def rows(n):
    rng=Random(84298);res=[];known=set()
    while len(res)<n:
        a=rng.choice((1,2,3));U=[0]*(3-a)+[1]*(a-1)+[2,3]
        v=rng.sample(range(1,8),4)
        if len(res)%3==2:
            v[2]=v[0];rng.shuffle(v)
        s=[rng.randrange(8) for j in range(3)];s.append(s[0]^s[1]^s[2]^v[0]^v[1]^v[2]^v[3])
        X=tuple(sorted(zip([0]*a+[1]*(4-a),s)));V=tuple(sorted(zip(U,v)));r=X,V
        if len(set(X))==4 and r not in known:res.append(r);known.add(r)
    return res
def minimal(records):
    f=next((r for r in records if not any(r[1]) and r[2]),None)
    if f:return [f],[1]
    profiles={}
    for r in records:
        z=small(r[1])
        if not any(z):continue
        if z in profiles:
            a=profiles[z];k=next(i for i,v in enumerate(z) if v)
            co=canonical([r[1][k],-a[1][k]])
            if co[0]*a[2]+co[1]*r[2]:return [a,r],co
        else:profiles[z]=r
    # There are few projective evaluation directions modulo the kernel.
    # Look for an actual three-term dependence that remains nonzero on the class.
    ret=list(profiles.values())
    for i,j,k in combinations(range(len(ret)),3):
        A=[ret[t] for t in (i,j,k)]
        u,v,w=[a[1] for a in A]
        a,b=next(((a,b) for a,b in combinations(range(5),2) if u[a]*v[b]!=u[b]*v[a]),(None,None))
        if a is None:continue
        cv=canonical([v[a]*w[b]-v[b]*w[a],w[a]*u[b]-w[b]*u[a],u[a]*v[b]-u[b]*v[a]])
        if all(cv) and all(dot(cv,x)==0 for x in zip(u,v,w)) and dot(cv,[q[2] for q in A]):
            return A,cv
    # General exact upper bound by a maximal independent set of observation rows.
    B=[];obs=[]
    for r in records:
        z=r[1]+[r[2]]
        if rank(B+[z])>len(B):B.append(z);obs.append(r)
    if not B:return [],[]
    # Incoming rank may be less than five on the restricted rows.
    if rank([x[:-1] for x in B])==len(B):return [],[]
    n=len(B);zz=[list(col)+[0]*(7-n) for col in zip(*(r[1] for r in obs))]
    for q in null(zz):
        co=canonical([Q(x) for x in q[:n]])
        if dot(co,[s[2] for s in obs]):return [r for r,c in zip(obs,co) if c],[c for c in co if c]
    return [],[]
def main():
    path=Path(__file__).resolve().parent
    M=json.loads((path/'A0006-edge-matrix.json').read_bytes());D=json.loads((path/'A0006-detector.json').read_bytes())
    rr=rows(int(sys.argv[1]) if len(sys.argv)>1 else 400);inv=inverse(M['edge_matrix'])
    probes=[evaluate_rows(rr,j,c,False) for j,c in M['edge_columns']]
    b=M['incoming_transpose'];y=list(map(Q,D['test_closed_edge']))
    records=[]
    for row,z in zip(rr,zip(*probes)):
        r=[dot(z,s) for s in zip(*inv)]
        u=[dot(r,col) for col in b];v=dot(r,y)
        if any(u) or v:records.append((row,u,v,r))
    result={}
    for label,allowed in [('all_axes_distinct',[r for r in records if len(set(a for _,a in r[0][1]))==4]),
                          ('at_most_one_pair',records)]:
        A,co=minimal(allowed);val=dot(co,[r[2] for r in A]);rankb=rank([r[1] for r in allowed])
        rankall=rank([r[1]+[r[2]] for r in allowed])
        if A:
            raw=[sum(c*r[3][j] for c,r in zip(co,A)) for j in range(7)]
            assert val and all(not dot(col,raw) for col in b)
            scale=val/Q(D['test_read'])
            chk=[s-scale*t for s,t in zip(raw,D['detector'])]
            assert rank([chk,D['outgoing']])==1
        result[label]=dict(nonzero_rows=len(allowed),distinct_profiles=len(set(small(r[1]) for r in allowed)),
            incoming_rank_observed=rankb,closed_input_rank_observed=rankall,probes=[r[0] for r in A],
            coefficients=co,test_read=str(val),reference_scale=str(val/Q(D['test_read'])) if A else None)
    print(json.dumps(result,indent=2))
if __name__=='__main__':controls();main()

