"""Generate two-loop graph weights from tree/box sewing, then integrate each UV Taylor jet."""
from itertools import combinations,permutations
from collections import Counter,defaultdict
from fractions import Fraction as F
from pathlib import Path
from hashlib import sha256
import json
from A0004_double_box import box,evaluate
LAB=(1,2,3,4)
CHANNEL={frozenset((1,2)):0,frozenset((3,4)):0,
         frozenset((2,3)):1,frozenset((1,4)):1,
         frozenset((1,3)):2,frozenset((2,4)):2}

def canon(adj,externals):
    core=[i for i in adj if i not in externals]
    assert len(core)==2 and all(len(adj[i])==3 for i in core)
    reads=[]
    for source,target in (core,core[::-1]):
        paths=[]
        for first in adj[source]:
            p,u=source,first
            labels=[]
            while u!=target:
                labels.append(externals[u])
                op=adj[u][:]
                op.remove(p)
                assert len(op)==1
                p,u=u,op[0]
            paths.append(tuple(labels))
        reads.append(tuple(sorted(paths)))
    return min(reads)

def sew():
    graphs={}
    for left in combinations(LAB,2):
        right=tuple(i for i in LAB if i not in left)
        legs=(right[0],right[1],'q','r')
        # One-loop data derive from a sewing of two four-trees: each factor
        # s/(t u) supplies the two remaining scalar propagator alternatives.
        cycles=[(legs[0],)+p for p in permutations(legs[1:]) if legs.index(p[0])<legs.index(p[-1])]
        assert len(cycles)==3
        for vertices in cycles:
            for first,second in permutations(left):
                adj={i:[] for i in range(6)}
                def edge(a,b): adj[a].append(b);adj[b].append(a)
                for i in range(4): edge(i,(i+1)%4)
                edge(4,5);edge(4,vertices.index('q'));edge(5,vertices.index('r'))
                labels={vertices.index(right[0]):right[0],vertices.index(right[1]):right[1],4:first,5:second}
                key=canon(adj,labels)
                chan=CHANNEL[frozenset(left)]
                if key in graphs:
                    assert graphs[key][0]==chan
                    graphs[key][1]+=1
                else:
                    graphs[key]=[chan,1]
    return graphs

def main():
    graphs=sew()
    sextic=defaultdict(F);details=[]
    for paths,(ch,visits) in sorted(graphs.items()):
        p,forests,multisets=box([(0,)+w+(5,) for w in paths])
        for inds,c in p.items():
            ii=list(inds);ii[ch]+=2
            sextic[tuple(ii)]+=c
        details.append(dict(paths=paths,channel=ch,sewing_visits=visits,
                            two_forests=forests,taylor_multisets=multisets))
    # Extract two coefficients before comparing with the published target.
    v0=evaluate(sextic,(1,0,-1));v1=evaluate(sextic,(1,1,-2))
    alpha=v0/2
    beta=(v1-66*alpha)/4
    for t in range(7):
        k=(1,t,-1-t)
        assert evaluate(sextic,k)==alpha*sum(i**6 for i in k)+beta*(k[0]*k[1]*k[2])**2
    norm=48*5791500
    assert (norm*alpha,norm*beta)==(438,-53)
    print(json.dumps(dict(script_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
        graph_count=len(graphs),marked_reads=sum(v[1] for v in graphs.values()),
        topology_counts=dict(Counter(str(sorted(map(len,k))) for k in graphs)),
        alpha_over_pi=str(alpha),beta_over_pi=str(beta),normalization=norm,
        scaled_values=[str(norm*alpha),str(norm*beta)],graphs=details),indent=2))
if __name__=='__main__':
    main()
