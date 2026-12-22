"""Use the known other field at the central leg when applying a restricted Ward variation.
A full minor modulo that already separated target field suffices. Each price
is for a classical separating collection of pure physical profiles.
"""
from ast import literal_eval
from collections import Counter
from itertools import permutations
from time import process_time
import argparse,json
from coherent_ward_profiles import (np,COST,read,check_stop,BothMenus,physical_blocks,leg_masks)
from restricted_ward_profiles import (build,spectator_table,pack_table,capacity_table,central_bounds,prepare,PRIMES)
from clifford_ward_closure import ROT
from flint import nmod_mat

def quotient(types,p):
    orbitreps=[m for m in range(1,256) if min(r[m] for r in ROT)==m]
    bounds={};details={}
    for it,(f,q) in enumerate(types):
        e=4-q;b0,inv=physical_blocks(e,p)
        fields=[x for _,x,a in b0 for _ in range(a.shape[1])]
        if len(set(fields))==1:continue
        for d in (-1,1):
            if abs(q-d)>4:continue
            src=e+d;ms=leg_masks(src);ix={m:k for k,m in enumerate(leg_masks(e))}
            bs,_=physical_blocks(src,p);assert len(set(g for _,g,_ in bs))==1
            a=inv[[k for k,x in enumerate(fields) if x==f]]
            ops=[]
            for j in range(8):
                op=np.zeros((len(ix),len(ms)),np.int64)
                for i,m in enumerate(ms):
                    if bool(m&(1<<j))!=(d==1):continue
                    op[ix[m^(1<<j)],i]=(-1)**((m&((1<<j)-1)).bit_count())
                ops.append(a@op%p)
            ranks={m:nmod_mat(np.column_stack([z for j,z in enumerate(ops) if m>>j&1]).tolist(),p).rank() for m in orbitreps}
            k=next(i for i in range(1,9) if all(r==len(a) for m,r in ranks.items() if m.bit_count()>=i))
            bounds[it,d]=k;details[str((f,q,d))]=dict(dimension=len(a),threshold=k,ranks=ranks)
    return bounds,details

class Rules:
    def __init__(self,m):
        self.m=m;types=sorted(m.types);sys,cl,meta=build(m,True,True)
        dim,_,sup=spectator_table(types);_,good,_=pack_table(sup);cap,_=capacity_table(good)
        cent,_=central_bounds(types,65521);self.km,self.un=prepare(types,cent,meta,sys,cl)
        q,detail=quotient(types,65521);q2,d2=quotient(types,65519);assert q==q2 and detail==d2
        self.details=detail;self.n,self.ar,self.ir,self.heads,self.owner,self.ic,_=sys
        self.cl=cl;self.dim=dim;self.pack=cap;self.pp=np.array(PRIMES,np.int64)
        profiles=[tuple(sorted(zip(w,ch))) for w,ch in zip(m.word,m.q)]
        key={p:i for i,p in enumerate(profiles)}
        qs=[];outputs=[];opps=[];kk=[]
        for i,(sl,t,s) in enumerate(meta):
            d=types[t][1]-types[s][1]
            if (t,d) not in q:continue
            idx=self.owner[sl];seq=list(profiles[idx]);seq.remove(types[t])
            f,nq=types[t];seq.append(('H' if f=='C' else 'C',nq));other=key[tuple(sorted(seq))]
            qs.append(i);outputs.append(idx);opps.append(other);kk.append(q[t,d])
        self.qs=np.array(qs);self.qout=np.array(outputs);self.qopp=np.array(opps);self.qk=np.array(kk)
    def sufficient(self,bad,cl):
        r=self.dim[cl,bad[:,:,0].astype(np.uint8)+2*bad[:,:,1]]
        ix=np.minimum(65536,self.pp[r].prod(axis=1))
        return np.where(r.sum(axis=1)<=16,self.pack[ix],0)
    def step(self,v):
        dead=~v;caps=self.sufficient(dead[self.n],self.cl);ok=caps>=self.km
        ii=np.zeros(self.ic,bool);np.logical_or.at(ii,self.ir,ok[self.ar]);slots=np.logical_and.reduceat(ii,self.heads)
        a,b,c,ks,sl=self.un;un=self.sufficient(dead[a]|dead[b],c)>=ks
        np.logical_or.at(slots,sl,un);old=v.copy();np.logical_or.at(old,self.owner,slots)
        new=old.copy();np.logical_or.at(new,self.qout,v[self.qopp]&(caps[self.qs]>=self.qk))
        return new,int((old!=v).sum()),int((new!=old).sum())

def main():
    ap=argparse.ArgumentParser();ap.add_argument('rank',type=int);ap.add_argument('fees',nargs='+',type=float);o=ap.parse_args()
    tic=process_time();m=BothMenus();r=Rules(m);source=np.array(read(COST/'seeded-ward-profiles.json')['effective_prices'])
    for f in o.fees:
        v=np.append(source[:,o.rank-3]<=f,True);old=v.copy();hs=[]
        for j in range(65):
            check_stop();v,a,b=r.step(v);hs.append((a,b))
            if not a+b:break
        else:raise RuntimeError('iteration limit')
        ids=np.flatnonzero(v[:-1]&~old[:-1]).tolist();ww=Counter(-sum(m.q[i])//2 for i in ids)
        out=dict(rank=o.rank,cap=f,baseline=int(old[:-1].sum()),added=ids,weight_counts=ww,rounds=hs,
                 central_exact_ranks=r.details,cpu_s=process_time()-tic)
        check_stop();(COST/f'quotient-ward-r{o.rank}-f{int(f)}.json').write_text(json.dumps(out,separators=(',',':'))+'\n',encoding='ascii')
        print(o.rank,f,len(ids),dict(ww),hs,'cpu',round(out['cpu_s'],2),flush=True)
if __name__=='__main__':main()
