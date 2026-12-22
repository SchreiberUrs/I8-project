"""Search exact strict source visibility after fixing individual physical legs, including the two repeated momentum pairs."""
from itertools import combinations_with_replacement as combrep,product
from collections import Counter
from functools import cache
from random import Random
from time import process_time
import argparse,json
from single_site_tensor import COST,FREQ,PAT,np,angular,check_stop
from single_site_selection import inttable
from flint import nmod_mat
from ray_incidence_screen import grid,reduce
from bench_b21_join import single_core

def frames():
    levels=[[j for j in range(5) if j!=i] for i in (0,1,2,3,4,4)]
    pairs=list(combrep(range(4),2));fs=[]
    for i,ss in enumerate(levels):
        if i<2:
            rows=[]
            for a,b in pairs:
                u,v=FREQ[ss[a]],FREQ[ss[b]];t=tuple(x+y for x,y in zip(u,v))
                w=[x-y-z for x,y,z in zip(angular(i,t),angular(i,u),angular(i,v))];assert all(int(x)==x for x in w)
                rows.append(list(map(int,w)))
            fs.append(np.array(rows,dtype=object))
        else:fs.append(np.array([list(map(int,angular(i,FREQ[j]))) for j in ss],dtype=object))
    for i,f in enumerate(fs):
        sel=[pairs.index(v) for v in combrep(range(3),2)] if i<2 else [0,1,2]
        assert nmod_mat(np.asarray(f[sel]%1009,np.int64).tolist(),1009).rank()==len(sel)
    return levels,pairs,fs

def indices(key,pairs):
    opts=[]
    for i,k in enumerate(key):
        if i>=2:opts.append([k[0]] if k else [0,1,2])
        elif len(k)==2:opts.append([pairs.index(tuple(sorted(k)))])
        elif len(k)==1:opts.append([pairs.index(tuple(sorted((k[0],a)))) for a in range(3)])
        else:opts.append([pairs.index(v) for v in combrep(range(3),2)])
    return list(product(*opts))

def main():
    ap=argparse.ArgumentParser();ap.add_argument('seed',type=int);ap.add_argument('--cap',type=int,default=55);ap.add_argument('--prime',type=int,default=1009);z=ap.parse_args()
    single_core();check_stop();st=process_time();p=z.prime;levels,pairs,fs=frames();rng=Random(776+z.seed)
    with np.load(COST/'single-site-exact-tensor.npz') as f:base=inttable(f['tensor']);V=inttable(f['aux'])
    A,_=reduce(np.asarray(base%p,np.int64),np.asarray(V%p,np.int64),p)
    T=grid(A,fs,p).reshape((10,10,4,4,4,4,-1));seen=set();vis=[];probes=Counter();neg=Counter()
    def check(key):
        if key in seen:return
        seen.add(key);d=sum(map(len,key));probes[d]+=1
        I=indices(key,pairs);x=T[tuple(np.asarray(I,np.int64).T)];s=x[:,-1]
        if not np.any(s):neg[d]+=1;return
        x=x[np.any(x,axis=1)];it=nmod_mat(x.tolist(),p);r=it.rank()
        if nmod_mat(x[:,:-1].tolist(),p).rank()==r:return
        entry=dict(fixed=key,restricted_rows=len(I),rank=r,depth=d);vis.append(entry)
        if d>=6:return
        moves=[(i,b) for i,k in enumerate(key) if len(k)<PAT[i] for b in range(4)]
        rng.shuffle(moves)
        for i,b in moves:
            if process_time()-st>=z.cap:break
            q=list(key);q[i]=tuple(sorted((*q[i],b)));check(tuple(q))
    patterns=[u for u in product(*(range(n+1) for n in PAT)) if sum(u)==3]
    jobs=[]
    for shape in patterns:
        for fix in product(*(list(combrep(range(4),n)) for n in shape)):jobs.append(fix)
    rng.shuffle(jobs)
    for key in jobs:
        if len(seen)%32==0:check_stop()
        if process_time()-st>=z.cap:break
        check(key)
    best=sorted(vis,key=lambda x:(-x['depth'],x['rank'],x['restricted_rows']))
    out=dict(seed=z.seed,prime=p,queries=dict(probes),zero_source=dict(neg),visible_by_depth=dict(Counter(r['depth'] for r in vis)),best=best[:32],
             roles='The two equal-momentum pairs may have independent physical polarizations; each bilinear feature is twice the polarized diagonal.',cpu_s=process_time()-st)
    check_stop();(COST/f'polarized-slot-screen-{z.seed}.json').write_text(json.dumps(out)+'\n','ascii')
    print('queries',out['queries'],'visible',out['visible_by_depth'],'best',best[:2],'CPU',round(out['cpu_s'],2),flush=True)
if __name__=='__main__':main()
