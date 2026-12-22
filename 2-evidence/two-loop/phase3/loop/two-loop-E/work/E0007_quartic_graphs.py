"""Exact placement census. Allow multiedges, self-loops and bridges, mark a single coefficient."""
from collections import Counter,defaultdict
from itertools import combinations_with_replacement,combinations,permutations,product
from math import factorial
import json

V=range(5)
CAP=(4,3,3,3,3)
PAIR=list(combinations_with_replacement(V,2))
PERM=[(0,)+p for p in permutations(range(1,5))]
B=[(0,1,0),(1,2,0),(1,0,1),(2,1,1),(3,0,2)] # (r,D,N)
R=[(0,0,0),(1,1,0),(2,0,1)]

def sectors():
    possible=set();tested=0
    for bs in combinations_with_replacement(range(5),6):
        mb,db,nb=map(sum,zip(*(B[i] for i in bs)))
        for rs in combinations_with_replacement(range(3),10):
            mr,dr,nr=map(sum,zip(*(R[i] for i in rs)))
            m,d,n=3+mb+mr,db+dr,nb+nr
            assert m==d-3+2*n
            tested+=1
            if m<=15 and d>=18:
                assert m==15 and d==18 and n==0
                possible.add((bs.count(1),rs.count(0),rs.count(1)))
    assert possible=={(k,k-2,12-k) for k in range(2,7)}
    return tested,sorted(possible)

def canonical(edges):
    return min(tuple(sorted((min(p[a],p[b]),max(p[a],p[b])) for a,b in edges)) for p in PERM)

def routing(edges):
    adj=[[] for _ in V]; roots=list(V);chords=[]
    inc=[[0,0] for e in edges]
    def root(i):
        while roots[i]!=i:i=roots[i]
        return i
    for n,(a,b) in enumerate(edges):
        if root(a)==root(b):chords.append(n);continue
        roots[root(b)]=root(a)
        adj[a].append((b,n,1));adj[b].append((a,n,-1))
    if len(chords)!=2:return None
    for j,n in enumerate(chords):
        a,b=edges[n];inc[n][j]=1
        stack=[(b,-1,[])]
        while stack:
            u,old,walk=stack.pop()
            if u==a:
                for e,sg in walk:inc[e][j]=sg
                break
            for v,e,sg in adj[u]:
                if v!=old:stack.append((v,u,walk+[(e,sg)]))
        else:raise AssertionError('Spanning-tree path missing.')
    flux=[ [0,0] for t in V]
    for (a,b),v in zip(edges,inc):
        for j in range(2):flux[a][j]+=v[j];flux[b][j]-=v[j]
    assert all(x==[0,0] for x in flux)
    return [tuple(v) for v in inc]

def direction(v):
    return tuple(-x for x in v) if next((a for a in v if a),0)<0 else v

def incidences(edges,rr):
    slots=[[] for i in V]
    for (a,b),v in zip(edges,rr):
        slots[a].append(v);slots[b].append(tuple(-q for q in v))
    for i in V:slots[i]+=[None]*(CAP[i]-len(slots[i]))
    return slots

def local(legs,quartic,external_t=False):
    tally=Counter()
    # Internal T gets a half-edge. The bare slot is separate. Keep a,b in
    # one fixed order: M antisymmetrizes them, so the reverse is redundant.
    for t in (range(4) if quartic else (None,)):
        if t is not None and (legs[t] is None)!=external_t:continue
        for bare in range(len(legs)):
            if bare==t:continue
            ab=[legs[i] for i in range(len(legs)) if i!=t and i!=bare]
            assert len(ab)==2
            for rs in product((0,1),repeat=2):
                ones=[direction(v) if v is not None else None for v,r in zip(ab,rs) if r]
                if any(v in (None,(0,0)) for v in ones):continue
                debt=int(len(ones)==2 and ones[0]==ones[1])
                tally[rs.count(0),debt]+=1
    return tally

def graph_counts(edges,allowed,external_t=False):
    rr=routing(edges);legs=incidences(edges,rr);dirs=list(map(direction,rr))
    nonzero=set(dirs)-{(0,0)};assert 1<=len(nonzero)<=3
    states=Counter({(0,0):1})
    for i,vs in enumerate(legs):
        nxt=Counter()
        vertex=local(vs,i==0,external_t)
        for (k,x),c in states.items():
            for (l,y),d in vertex.items():
                if k+l<=4:nxt[k+l,x+y]+=c*d
        states=nxt
    counts=Counter()
    for k,h0,_ in allowed:
        for ii in combinations(range(6),k):
            v=[dirs[i] for i in ii]
            if (0,0) in v:continue
            bdebt=len(v)-len(set(v))
            for (a,rdebt),c in states.items():
                if a==h0:counts[bdebt+rdebt]+=c
    return counts,rr

def census():
    tested,allowed=sectors()
    examples={};labels=Counter()
    for edges in combinations_with_replacement(PAIR,6):
        deg=Counter(x for e in edges for x in e)
        if any(deg[i]>CAP[i] or deg[i]==0 for i in V):continue
        rr=routing(edges)
        if rr is None:continue
        key=canonical(edges);labels[key]+=1
        if key not in examples:examples[key]=None
    domains=defaultdict(Counter);aggregate=Counter();minima=Counter()
    optimistic={};external_min=Counter()
    for edges in sorted(examples):
        c,rr=graph_counts(edges,allowed)
        assert not c[0] and not c[1]
        extra,_=graph_counts(edges,allowed,external_t=True)
        assert not extra[0]
        external_min[str(min(extra)) if extra else 'row_impossible_or_no_external_T']+=1
        has_bridge=(0,0) in rr
        domain='with_bridge' if has_bridge else '1PI'
        degrees=Counter(x for e in edges for x in e)
        tag=f'{domain}_quartic_external_{CAP[0]-degrees[0]}'
        domains[tag]['shapes']+=1;domains[tag]['vertex_labelings']+=labels[edges]
        if c:
            minima[str(min(c))]+=1
            for n,value in c.items(): aggregate[n]+=value
            if min(c) not in optimistic:
                optimistic[min(c)]=dict(edges=edges,loop_incidence=rr,placement_count_at_minimum=c[min(c)])
        else:minima['row_impossible']+=1
        # Orbit-stabilizer check on four labelled cubic vertices.
        assert factorial(4)%labels[edges]==0
    assert aggregate and min(aggregate)>=2
    return dict(raw_operator_multisets=tested,saturated_multisets=allowed,connected_graphs_with_labelled_vertices=sum(labels.values()),
                connected_graph_isomorphism_classes=len(labels),classes_by_topology=dict(domains),
                classes_by_least_marks=dict(minima),optimistic_candidate_count_by_marks=dict(sorted(aggregate.items())),
                example_at_least_marks=optimistic[min(optimistic)],physical_marks_available=1,
                external_T_required_internal_marks_by_shape=dict(external_min),external_T_internal_marks_available=0,
                convention='Bare slot and each internal T half-edge distinct. One order for the two M-contracted R slots. Edge instances fixed per graph; no automorphism or amplitude weights.')
if __name__=='__main__':print(json.dumps(census(),indent=2))
