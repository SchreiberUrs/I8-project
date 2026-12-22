"""Compare split PBW section evaluations to unsplit 14-column determinant polynomials on the same flags."""
from collections import defaultdict
from functools import cache
from itertools import combinations,product,islice
from pathlib import Path
import json
import numpy as np
from B11_hook_reference import setup
from B11_hook_exact import W,frame,permuted_node
from B11_contacts import exterior,closed_masks,emap,es,digest
P=1009
def choices(key_profile):
    parts=[]
    for l,r in key_profile:
        vals=[sum(1<<j for j in (*a,*b)) for a in combinations(range(3),l-2) for b in combinations(range(3,6),r-2)]
        parts.append(vals)
    return list(islice(product(*parts),5))
def raw(c,nu,keys,l,lab):
    nodes,ne,edges=c;ordinary=exterior(l,P)
    bracket=(exterior(l[:2],P)+exterior(l[2:],P))%P
    ma=ordinary[closed_masks(es)][emap]
    mass=np.ones(5040,dtype=np.int64)
    for e in edges:mass=mass*ma[:,es.index(tuple(e))]%P
    @cache
    def aug(mask):
        return exterior([*l,*[row for h,row in enumerate(lab) if mask>>h&1]],P)
    ans=np.zeros(len(keys),dtype=np.int64)
    for b in product((0,1),repeat=ne):
        factors=[];mult=mass*((-1)**sum(b))
        for i,(ll,rr,closed,op) in enumerate(nodes):
            seq=tuple([2*j+s for j in closed for s in (0,1)]+[2*h+(b[e]^s) for e,s,h in op])
            if len(set(seq))<len(seq):break
            ix,sign=permuted_node(seq);mult=mult*sign%P
            if i<nu[0]:factors.append(ix)
            else:mult=mult*(ordinary if ll else bracket)[ix]%P
        else:
            for j,k in enumerate(keys):
                val=mult
                for h,ix in zip(k,factors):val=val*aug(h)[ix]%P
                ans[j]=(ans[j]+val.sum())%P
    # The split evaluator defines its mass as the positive product of a left and
    # right 2x2 minor. The physical 4x4 minor in little-pair order is its negative.
    return ans*((-1)**len(edges))%P
def main():
    setup()
    import B5_fourspan_mixed as M
    from B5_fourspan_cluster_five import Eval
    l,lab,_=frame(89801,P);fac=M.tables(1);pool=defaultdict(list);deps=[Path(__file__),W/'B11_hook_exact.py',W/'B11_contacts.py',W/'B11_hook_reference.py',W/'B5_fourspan_mixed.py',W/'B5_fourspan_cluster_five.py']
    for name,n in [('110',4),('220',12),('310',12),('400',12)]:
        f=W/f'B5-4D-mixed-{name}-{n}.json';deps.append(f)
        pool[tuple(map(int,name))].extend((i,x['tensor']) for i,x in enumerate(json.loads(f.read_bytes())['columns']))
    f=W/'B5-4D-cluster-five-15.json';deps.append(f)
    for i,x in enumerate(json.loads(f.read_bytes())['columns']):pool[M.order[5+x['label']]].append((i,x['tensor']))
    rec={};nt=nn=0
    for nu in sorted(pool):
        use=[];kinds=set()
        for i,c in sorted(pool[nu],key=lambda z:(z[1][1],z[0])):
            profile=[n[:2] for n in c[0][:nu[0]]]
            key=(c[1],len(c[2]),any(n[0]==0 for n in c[0]))
            if key in kinds:continue
            kinds.add(key)
            keys=choices(profile)
            rev=[tuple(((m&7)<<3)|(m>>3) for m in k) for k in keys]
            keys=sorted(set(keys+rev))
            fast=Eval(nu,[[{k:1}] for k in keys],1,fac).evaluate(c).reshape(-1)%P
            direct=raw(c,nu,keys,l,lab)
            assert np.array_equal(fast,direct),(nu,i,fast,direct)
            if not np.any(direct):continue
            use.append(dict(graph_index=i,little_edges=c[1],mass_count=len(c[2]),symplectic_pair_nodes=sum(n[0]==0 for n in c[0]),keys=keys,values=direct.tolist()))
            nt+=len(direct);nn+=int(np.count_nonzero(direct))
            if len(use)==3:break
        assert use
        rec[''.join(map(str,nu))]=use
    dst=W/'B11-row-signs.json'
    dst.write_text(json.dumps(dict(frame=89801,prime=P,PBW_raw_coefficients=nt,nonzero=nn,
        graph_samples=rec,inputs={s.name:digest(s) for s in deps}),indent=2)+'\n',encoding='utf-8')
    print('matched raw determinants',nt,nn,dict((k,len(v)) for k,v in rec.items()),digest(dst),flush=True)
if __name__=='__main__':main()

