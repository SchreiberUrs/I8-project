"""Look for strict normalized comparisons supported on sparse ray-to-ray polarization graphs."""
from collections import Counter,defaultdict
from functools import cache
from itertools import product,combinations
from math import prod
from time import process_time
import argparse,json

from single_site_selection import inttable
from flint import nmod_mat
from single_site_tensor import FREQ,DIMS,angular,check_stop,COST,np,PAT
from bench_b21_join import single_core
def grid(a,v,p=0):
    t=a.reshape(DIMS+(-1,))
    for i,f in enumerate(v):
        u=np.moveaxis(t,i,0)
        if p:b=(np.asarray(f%p,np.int64)@u.reshape(u.shape[0],-1))%p
        else:b=f@u.reshape(u.shape[0],-1)
        t=np.moveaxis(b.reshape((len(f),)+u.shape[1:]),0,i)
    return t.reshape(-1,a.shape[-1])
def rref(x,p):
    m,r=nmod_mat(x.tolist(),p).rref();a=np.array(m.tolist()[:r],np.int64).reshape(r,x.shape[1])
    return [int(np.flatnonzero(row)[0]) for row in a],a
def reduce(a,v,p):
    vi,rr=rref(v,p);assert not any(rr[:,-1])
    t=(a-a[:,vi]@rr)%p;c,b=rref(t[:,:-1],p);return np.column_stack((t[:,c],t[:,-1])),len(vi)
def describe(dst):
    sites=(0,1,2,3,4,4);edges=[tuple(sorted((i,j))) for i,j in zip(sites,dst)]
    all_edges=[e for e,n in zip(edges,PAT) for _ in range(n)]
    freq=Counter(all_edges);degrees=Counter(q for e in all_edges for q in e)
    ds=sum(len(set(a+b))==4 for a,b in combinations(all_edges,2));src=Counter(x for n,v in zip(PAT,dst) for x in [v]*n)
    return dict(disjoint=ds,blades=len(freq),largest_blade=max(freq.values()),peak=max(degrees.values()),target_kinds=len(src),
        peak_target=max(src.values()),fifth_collision=int(dst[-2]==dst[-1]),shape=tuple(sorted(degrees.values(),reverse=True)),
        edge_shape=tuple(sorted(freq.values(),reverse=True)),colors=tuple(sorted(src.values(),reverse=True)),
        pairs=sum(x==sites[j] and y==sites[i] for i,x in enumerate(dst) for j,y in enumerate(dst) if j>i),
        incoming5=src.get(4,0),isolated=sum(all(len(set(a+b))<4 for b in all_edges) for a in all_edges))
def dictionary():
    levels=[[j for j in range(5) if j!=i] for i in (0,1,2,3,4,4)]
    fs=[np.array([[int(x) for x in angular(i,FREQ[j])] for j in l],dtype=object) for i,l in enumerate(levels)]
    return list(product(*levels)),fs
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--prime',type=int,default=1009);z=ap.parse_args();p=z.prime;st=process_time();check_stop();single_core()
    with np.load(COST/'single-site-exact-tensor.npz') as f:base=inttable(f['tensor']);V=inttable(f['aux'])
    ids,fs=dictionary();a=grid(np.asarray(base%p,np.int64),fs,p);A,aux=reduce(a,np.asarray(V%p,np.int64),p)
    desc=[describe(dst) for dst in ids];groups=defaultdict(list);simple=('disjoint','blades','largest_blade','peak','target_kinds','peak_target','pairs','isolated','incoming5')
    for i,v in enumerate(desc):
        if not np.any(A[i]):continue
        for k,y in v.items():groups[str((k,y))].append(i)
        for k in simple:
            y=v[k]
            for t in range(1,16):
                if y<=t:groups[str((k,'<=',t))].append(i)
                if y>=t:groups[str((k,'>=',t))].append(i)
        for k,l in combinations(('blades','peak','fifth_collision','pairs','target_kinds','isolated','peak_target','incoming5'),2):
            groups[str((k,v[k],l,v[l]))].append(i)
    idx=[i for i in range(len(A)) if np.any(A[i])];groups['all nonzero']=idx;seen={};best=[];checked=0
    for name,S in sorted(groups.items(),key=lambda r:len(r[1])):
        check_stop()
        if not np.any(A[S,-1]):continue
        t=tuple(S)
        if t not in seen:
            src=nmod_mat(A[S].tolist(),p);rr=src.rank();rd=nmod_mat(A[S,:-1].tolist(),p).rank()
            seen[t]=(rr,rd)
        rr,rd=seen[t];checked+=1
        if rr>rd:best.append((rr,len(S),name,S))
    best.sort();result=dict(prime=p,auxrank=aux,global_shape=A.shape,rows=len(ids),nonzero=len(idx),screened=checked,unique=len(seen),
        supporting=[dict(rank=int(rank),size=len(v),label=name,ids=v) for rank,n,name,v in best[:16]],
        cpu_s=process_time()-st)
    check_stop();(COST/f'ray-incidence-screen-{p}.json').write_text(json.dumps(result,separators=(',',':'))+'\n','ascii')
    print('screen',checked,'unique',len(seen),'positive',len(best),'best',[(r,n,k) for r,n,k,s in best[:6]],'cpu',round(process_time()-st,2),flush=True)
if __name__=='__main__':main()
