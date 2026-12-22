"""Field-content support of the actual upper transpose and structural
coupling of its nine-field columns to the conserved rigid probes.
"""
from collections import Counter,deque
from pathlib import Path
from itertools import combinations
import json
from A0012_direct_probe_counts import read
from A0013_angular_transfer import controls
ROOT=Path(__file__).resolve().parent
def L(s):return json.loads((ROOT/(s+'.json')).read_bytes())
def name(x):return ','.join(map(str,x))
def main():
    controls();upper=L('A0012-direct-probe-counts')['upper_subleading_queries']
    mix=L('A0013-form-ward-counts')['rows'];W={tuple(r[:3]):r[3] for r in L('A0013-ward-blocks')['rows']}
    shape={}
    for n,h,c,s,g,a in mix:
        if g!='action' or n<4:continue
        x=(h,c,s);ok=bool(upper.get(name(x)));w=W[x];t=shape.setdefault(n,[0]*6)
        for i,v in enumerate([1,int(ok),a,a*ok,w,w*ok]):t[i]+=v
    top={x:set() for x in W if sum(x)==9};anchors=[x for x in top if upper.get(name(x))]
    rows=[]
    for n,h,c,s,g,m in L('A0012-lower-chart-dimensions')['rows']:
        if n!=9 or not m:continue
        z=(h,c,s);v={x:k for x,k in read(z,7,g,True).items() if sum(x)==9}
        # Independently insert the linear constant supersymmetry action.
        direct=Counter()
        if h:direct[h-1,c,s+1]+=h
        if c:direct[h,c-1,s+1]+=c
        if s:direct[h+1,c,s-1]+=s;direct[h,c+1,s-1]+=s
        assert v==dict(direct)
        for x,y in combinations(v,2):top[x].add(y);top[y].add(x)
        rows.append([name(z),{name(x):k for x,k in v.items()}])
    dist={x:0 for x in anchors};todo=deque(anchors)
    while todo:
        x=todo.popleft()
        for y in top[x]:
            if y not in dist:dist[y]=dist[x]+1;todo.append(y)
    assert len(dist)==len(top)==30 and len(anchors)==5
    print(json.dumps(dict(columns=['histograms','upper_live_histograms','all_mixed','upper_live_mixed','all_Ward','upper_live_Ward'],
        by_valence=shape,ninth_anchors={name(x):upper[name(x)] for x in anchors},
        ninth_possible_rigid_actions=rows,distances={name(x):d for x,d in dist.items()},
        counts_at_distance=dict(Counter(dist.values())),structural_edges=sum(map(len,top.values()))//2,
        meaning='Distances are in the possible field-content graph of the rigid constant-SUSY action. Connectivity does not imply nonzero projected matrix entries or numerical adjoint weights.'),indent=2))
if __name__=='__main__':main()
