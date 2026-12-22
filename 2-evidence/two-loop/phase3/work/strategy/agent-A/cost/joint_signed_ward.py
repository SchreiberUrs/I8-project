"""Joint exact generic ranks for signed, species-resolved Ward variations at a cheap cutoff."""
from ast import literal_eval
from collections import Counter,defaultdict
from functools import cache
from time import process_time
import argparse,json
from clifford_ward_closure import make,Single
from coherent_ward_profiles import np,BothMenus,WEIGHTS,physical_blocks,leg_masks,COST,read,check_stop
from ward_physical_fock import spin_generators
from flint import nmod_mat

def masks(types):
    raw=read(COST/'coherent-ward-profiles.json')['verified_local_masks']
    tab=np.zeros((len(types),2,4),np.int64)
    for key,v in raw.items():
        f,q,ir,d,output=literal_eval(key)
        outs=sorted({g for g,k in types if k==q+d})
        s=sum(1<<outs.index(g) for g in output)
        tab[types.index((f,q)),(d+1)//2,s]|=v
    return tab

class Ranks:
    def __init__(self,p,seed):
        self.p=p;self.seed=seed
        rng=np.random.default_rng(seed);I=np.eye(8,dtype=np.int64)
        roots=spin_generators();roots=roots+[x.T for x in roots]
        assert all(not np.any(x@x) for x in roots)
        self.frames=[]
        for leg in range(8):
            g=I.copy()
            for _ in range(5):
                for k in rng.permutation(6):
                    g=(I+int(rng.integers(1,p))*roots[k])@g%p
            inv=np.array(nmod_mat(g.tolist(),p).inv().tolist(),np.int64)
            self.frames.append((inv,g.T))
        self.used=Counter()
    @cache
    def subspace(self,di,ms):
        p=self.p;blocks=[]
        for i,m in enumerate(ms):
            ids=[j for j in range(8) if m>>j&1]
            if ids:
                b=self.frames[i][di][ids];blocks.append(np.column_stack((b,((i+1)*b)%p)))
        if not blocks:return np.eye(8,dtype=np.int64)
        mat=np.vstack(blocks);nr=len(mat)
        if nr>15:return np.empty((0,8),np.int64)
        a=nmod_mat(mat.tolist(),p);z,k=a.nullspace();self.used['nuisance kernels']+=1
        if 16-k!=nr:return np.empty((0,8),np.int64)
        # The first 8 coordinates are the actual supercharge at the central slope zero.
        sub=np.array(z.tolist(),np.int64)[:8,:k].T
        return sub[sub.any(axis=1)]
    @cache
    def operations(self,e,d,srcfield,unknown):
        p=self.p;ms=leg_masks(e+d);out=leg_masks(e);ix={m:k for k,m in enumerate(out)}
        bs,_=physical_blocks(e+d,p);bo,inv=physical_blocks(e,p)
        b=np.column_stack([a for _,f,a in bs if f==srcfield])
        fields=[f for _,f,col in bo for _ in range(col.shape[1])]
        proj=inv[[i for i,f in enumerate(fields) if f in unknown]];ops=[]
        for j in range(8):
            a=np.zeros((len(out),b.shape[1]),np.int64)
            for i,m in enumerate(ms):
                if bool(m>>j&1)!=(d==1):continue
                a[ix[m^(1<<j)]]=(-1)**((m&((1<<j)-1)).bit_count())*b[i]
            ops.append(proj@a%p)
        return np.asarray(ops)
    def rank(self,e,unknown,profile,items):
        cols=[];p=self.p
        for (d,f),ms in zip(items,profile):
            u=self.subspace((d+1)//2,ms)
            if not len(u):continue
            ops=self.operations(e,d,f,unknown)
            x=(u@ops.reshape(8,-1)%p).reshape(-1,ops.shape[1],ops.shape[2])
            cols.extend(list(x))
        if not cols:return 0
        self.used['central image ranks']+=1
        return nmod_mat(np.column_stack(cols).tolist(),p).rank()

def body(m,w,rank,fee,ctl,r2,single,maxchecks,screen):
    t=process_time();types,n,cl,heads,ix=make(m,w);tbl=masks(types)
    bits=np.array([j.bit_count() for j in range(256)],np.int64)
    charge=np.array([q for f,q in types]);e=4+2*w+charge[cl].sum(axis=1)
    source=read(COST/'seeded-ward-profiles.json')['effective_prices']
    v=np.array([x[rank-3]<=fee for x in source]+[True]);old=v.copy();sent=len(m.q)
    shape={d:{f:sum(a.shape[1] for _,g,a in physical_blocks(d,ctl.p)[0] if g==f) for f in ['H','C','S']} for d in range(9)}
    target=np.empty(heads.shape,dtype='<U1')
    for i,(pair,slots,deg) in enumerate(zip(heads,cl,e)):
        rr=Counter(types[j] for j in slots)
        for j,k in enumerate(pair):
            if k==sent:target[i,j]='';continue
            rem=Counter(zip(m.word[k],m.q[k]))-rr
            assert sum(rem.values())==1
            f,q=next(iter(rem));assert q==4-deg;target[i,j]=f
    success={};failed=set();hist=[];sample=[];newchecks=0;summary=Counter()
    for it in range(55):
        check_stop()
        prev=v.copy()
        for deg in range(1,8):
            rows=np.where((e==deg)&~v[heads].all(axis=1))[0]
            if not len(rows):continue
            items=[(d,f) for d in (-1,1) for f in sorted(g for g,b in shape[deg+d].items() if b)]
            mat=[];caps=[]
            for d,field in items:
                di=(d+1)//2;src=sorted(g for g,b in shape[deg+d].items() if b).index(field)
                bad=~prev[n[rows,di,:,:,src]];ids=bad[:,:,0].astype(np.int64)+2*bad[:,:,1]
                ms=tbl[cl[rows],di,ids];num=bits[ms].sum(axis=1)
                cap=np.clip(16-num,0,8)*shape[deg+d][field]
                # For a complete source, retain the exact exterior bound for any central dimension.
                if len([x for x in shape[deg+d].values() if x])==1:
                    from math import comb
                    k=np.clip(16-num,0,8)
                    rem=np.array([comb(8-int(u),deg) if d==-1 else comb(8-int(u),deg-int(u)) if deg>=int(u) else 0 for u in k])
                    cap=np.minimum(cap,sum(shape[deg].values())-rem)
                caps.append(cap);mat.append(ms)
            dims=sum(np.array([[shape[deg].get(str(f),0) for f in t] for t in target[rows]]).T*(~prev[heads[rows]]).T)
            valid=sum(caps)>=dims
            summary['reachable before exact rank']+=int(valid.sum());summary['outside this dimensional screen']+=int((~valid).sum())
            for idx,r in zip(np.flatnonzero(valid),rows[valid]):
                unknown=tuple(sorted(f for k,f in zip(heads[r],target[r]) if k!=sent and not prev[k]))
                vv=np.stack([ms[idx] if cap[idx]>0 else np.full(8,255) for ms,cap in zip(mat,caps)],axis=1)
                seq=tuple(sorted(tuple(map(int,l)) for l in vv))
                key=(int(deg),unknown,seq)
                if key in failed:continue
                if key not in success:
                    if screen or newchecks>=maxchecks:continue
                    newchecks+=1
                    if newchecks%60==0:check_stop()
                    pp=tuple(zip(*seq));dim=sum(shape[deg][f] for f in unknown)
                    if ctl.rank(deg,unknown,pp,items)!=dim:failed.add(key);continue
                    if r2 and r2.rank(deg,unknown,pp,items)!=dim:
                        failed.add(key);continue
                    success[key]=dim
                    if len(sample)<80:sample.append(dict(degree=deg,unknown=unknown,items=items,spectator_masks=seq,rank=dim))
                v[heads[r]]=True
        a=int((v!=prev).sum());b=0
        if single is not None:
            u=single.step(v);b=int((u!=v).sum());v=u
        hist.append((a,b))
        print('round',it,'gains',a,b,'checks',newchecks,'passed keys',len(success),'candidate records',dict(summary),'cpu',round(process_time()-t,2),flush=True)
        if a+b==0:break
    ids=np.flatnonzero(v[:-1]&~old[:-1]).tolist();assert not set(ids)-set(ix)
    return dict(w=w,rank=rank,fee=fee,screen=screen,baseline=int(old[ix].sum()),added=ids,rounds=hist,
        tests=newchecks,passes=len(success),candidates=summary,examples=sample,measured=ctl.used,cpu_s=process_time()-t)

def main():
    a=argparse.ArgumentParser();a.add_argument('w',type=int);a.add_argument('rank',type=int);a.add_argument('fee',type=float)
    a.add_argument('--single',action='store_true');a.add_argument('--two',action='store_true');a.add_argument('--screen',action='store_true');a.add_argument('--max',type=int,default=10000)
    o=a.parse_args();m=BothMenus();ctl=Ranks(65521,1397);r2=Ranks(65519,14491) if o.two else None
    s=Single(m) if o.single else None
    r=body(m,o.w,o.rank,o.fee,ctl,r2,s,o.max,o.screen)
    name=f'joint-ward-w{o.w}-r{o.rank}-f{int(o.fee)}'+('-screen' if o.screen else '-two' if o.two else '')+'.json'
    check_stop();(COST/name).write_text(json.dumps(r,separators=(',',':'))+'\n',encoding='ascii')
    print('final',len(r['added']),r['tests'],r['cpu_s'],flush=True)
if __name__=='__main__':main()
