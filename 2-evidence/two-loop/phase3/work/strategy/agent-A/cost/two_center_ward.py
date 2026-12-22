"""Test two central legs simultaneously on genuine spin frames and conserved signed momenta."""
from collections import Counter,defaultdict
from functools import cache
from itertools import combinations,product
from math import comb
from time import process_time
import argparse,json
from joint_signed_ward import (BothMenus,COST,Ranks,check_stop,leg_masks,masks,
                              nmod_mat,np,physical_blocks,read)

class PairMenu:
    def __init__(self,m,w):
        self.types=sorted(m.types);self.bits=[1<<(4*i) for i in range(len(self.types))]
        self.ds=[4-q for f,q in self.types]
        self.bydeg={d:[i for i,e in enumerate(self.ds) if e==d] for d in range(9)}
        self.pairs={e:[(i,j) for a in range(9) for i,j in product(self.bydeg[a],self.bydeg.get(e-a,()))] for e in range(17)}
        self.ids={};self.rest=set();self.tbl=masks(self.types)
        for k,(fields,qs) in enumerate(zip(m.word,m.q)):
            if sum(qs)!=-2*w:continue
            word=tuple(sorted(self.types.index(z) for z in zip(fields,qs)))
            self.ids[self.code(word)]=k
            for i,j in combinations(range(9),2):
                self.rest.add(word[:i]+word[i+1:j]+word[j+1:])
        self.dims=[sum(b.shape[1] for _,field,b in physical_blocks(d,65521)[0] if field==f)
                   for (f,q),d in zip(self.types,self.ds)]
        self.w=w
    def code(self,word):return sum(self.bits[i] for i in word)
    def candidates(self,v,lim,stats,windows=False):
        for rest in sorted(self.rest):
            base=self.code(rest);e=8+2*self.w+sum(self.types[i][1] for i in rest)
            unknown=tuple((i,j) for i,j in self.pairs[e] if not v[self.ids[base+self.bits[i]+self.bits[j]]])
            if not unknown:continue
            stats['nonempty']+=1
            dim=sum(self.dims[i]*self.dims[j] for i,j in unknown)
            if dim>lim and not windows:continue
            stats['within dimension limit']+=1;caps={t:0 for t in unknown};items=[]
            for d in (-1,1):
                di=(d+1)//2
                for i,j in self.pairs.get(e+d,()):
                    hits=[(x,y) for x,y in unknown if (x==i and self.ds[y]==self.ds[j]-d) or
                                                       (y==j and self.ds[x]==self.ds[i]-d)]
                    if not hits:continue
                    src=base+self.bits[i]+self.bits[j];ms=[]
                    for s in rest:
                        mask=0
                        for pos,t in enumerate(self.bydeg.get(self.ds[s]-d,())):
                            if not v[self.ids[src-self.bits[s]+self.bits[t]]]:mask|=1<<pos
                        ms.append(int(self.tbl[s,di,mask]))
                    k=16-sum(x.bit_count() for x in ms)
                    if k<=0:continue
                    items.append((d,i,j,tuple(ms)))
                    for pair in hits:caps[pair]+=k*self.dims[i]*self.dims[j]
            if windows:
                # A selected subset may use any sources having no output in its complement.
                # All crossed ordered central configurations were included in unknown above.
                sig={}
                for d,i,j,ms in items:
                    sig[d,i,j]=frozenset((x,y) for x,y in unknown if
                       (x==i and self.ds[y]==self.ds[j]-d) or (y==j and self.ds[x]==self.ds[i]-d))
                sets=set(sig.values())
                for lo in range(max(0,e-8),min(e,8)+1):
                    for hi in range(lo,min(min(e,8)+1,lo+4)):
                        sets.add(frozenset(z for z in unknown if lo<=self.ds[z[0]]<=hi))
                sets.add(frozenset(unknown))
                for sub in sets:
                    if not sub:continue
                    h=sum(self.dims[i]*self.dims[j] for i,j in sub)
                    if h>lim:continue
                    allowed=[(d,i,j,ms) for d,i,j,ms in items if sig[d,i,j]<=sub]
                    cap=Counter()
                    for d,i,j,ms in allowed:
                        for zz in sig[d,i,j]:
                            cap[zz]+=(16-sum(x.bit_count() for x in ms))*self.dims[i]*self.dims[j]
                    if any(cap[i,j]<self.dims[i]*self.dims[j] for i,j in sub):continue
                    if sum((16-sum(x.bit_count() for x in ms))*self.dims[i]*self.dims[j] for d,i,j,ms in allowed)<h:continue
                    ids=sorted({self.ids[base+self.bits[i]+self.bits[j]] for i,j in sub})
                    stats['feasible windows']+=1
                    yield h,tuple(sorted(sub)),allowed,ids,rest
                continue
            if any(caps[i,j]<self.dims[i]*self.dims[j] for i,j in unknown):continue
            if sum((16-sum(x.bit_count() for x in ms))*self.dims[i]*self.dims[j] for d,i,j,ms in items)<dim:continue
            ids=sorted({self.ids[base+self.bits[i]+self.bits[j]] for i,j in unknown})
            stats['dimension feasible']+=1
            yield dim,unknown,items,ids,rest

class PairRanks(Ranks):
    @cache
    def global_parameters(self,d,ms):
        di=(d+1)//2;p=self.p;blocks=[]
        for leg,mask in enumerate(ms):
            ix=[a for a in range(8) if mask>>a&1]
            if ix:
                h=self.frames[leg][di][ix];blocks.append(np.column_stack((h,(leg+2)*h%p)))
        if not blocks:return np.eye(16,dtype=np.int64)
        n=sum(len(u) for u in blocks)
        if n>=16:return np.zeros((0,16),np.int64)
        mat=nmod_mat(np.vstack(blocks).tolist(),p);z,k=mat.nullspace()
        if n+k!=16:return np.zeros((0,16),np.int64)
        return np.array(z.tolist(),np.int64)[:,:k].T
    def certify(self,menu,unknown,items,dim):
        p=self.p;heads=[];ends={};offset=0
        for x,y in unknown:
            h=menu.dims[x]*menu.dims[y];ends[x,y]=slice(offset,offset+h);offset+=h
        assert dim==offset
        for d,i,j,ms in items:
            u=self.global_parameters(d,ms)
            if not len(u):continue
            a,b=menu.ds[i],menu.ds[j];f,g=menu.types[i][0],menu.types[j][0]
            # Signed spinor scale for contraction: mu_0=1 and mu_1=-8.
            aparam=u[:,:8];bparam=(u[:,:8]+u[:,8:])%p
            if d==1:bparam=-8*bparam%p
            A={};B={}
            for x,y in unknown:
                if y==j and menu.ds[x]==a-d:
                    mats=self.operations(a-d,d,f,(menu.types[x][0],))
                    A[x]=(aparam@mats.reshape(8,-1)%p).reshape(len(u),menu.dims[x],menu.dims[i])
                if x==i and menu.ds[y]==b-d:
                    mats=self.operations(b-d,d,g,(menu.types[y][0],))
                    B[y]=(bparam@mats.reshape(8,-1)%p).reshape(len(u),menu.dims[y],menu.dims[j])
            I=np.eye(menu.dims[i],dtype=np.int64);J=np.eye(menu.dims[j],dtype=np.int64)
            for k in range(len(u)):
                h=np.zeros((dim,menu.dims[i]*menu.dims[j]),np.int64)
                for x,z in A.items():h[ends[x,j]]=np.kron(z[k],J)
                for y,z in B.items():h[ends[i,y]]=(-1)**a*np.kron(I,z[k])
                if h.any():
                    h=h[:,h.any(axis=0)]
                    heads.append(h)
            # Check blockwise to avoid holding very wide dense joins.
            if sum(z.shape[1] for z in heads)>4*dim:
                rr,rank=nmod_mat(np.column_stack(heads).T.tolist(),p).rref()
                if rank==dim:return rank
                heads=[np.asarray(rr.tolist()[:rank],np.int64).T] if rank else []
        return nmod_mat(np.column_stack(heads).tolist(),p).rank() if heads else 0

def main():
    ap=argparse.ArgumentParser();ap.add_argument('w',type=int);ap.add_argument('r',type=int);ap.add_argument('fee',type=float)
    ap.add_argument('--limit',type=int,default=180);ap.add_argument('--tests',type=int,default=100)
    ap.add_argument('--seconds',type=int,default=120);ap.add_argument('--screen',action='store_true')
    ap.add_argument('--windows',action='store_true');z=ap.parse_args();tic=process_time();m=BothMenus();menu=PairMenu(m,z.w)
    rates=read(COST/'joint-ward-profiles.json')['effective_prices'];v=np.array([p[z.r-3]<=z.fee for p in rates])
    stats=Counter();cands=list(menu.candidates(v,z.limit,stats,z.windows));print('screen',stats,'CPU',round(process_time()-tic,2),flush=True)
    cands.sort(key=lambda s:(s[0],-len(s[3])));seen=set();passed=set();added=set();examples=[];failed=[]
    if not z.screen:
        A=PairRanks(65521,51713);B=PairRanks(65519,51817)
        for dim,unk,items,ids,rest in cands:
            check_stop()
            if len(seen)>=z.tests or process_time()-tic>z.seconds:break
            if not set(ids)-added:continue
            key=(unk,tuple(items))
            if key in seen:
                if key in passed:added.update(ids)
                continue
            seen.add(key);rk=A.certify(menu,unk,items,dim)
            if rk==dim and B.certify(menu,unk,items,dim)==dim:
                added.update(ids);passed.add(key)
                examples.append(dict(rest=rest,unknown=unk,items=items,ids=ids,dimension=dim))
            elif len(failed)<20:failed.append((dim,rk,len(items)))
    info=dict(w=z.w,r=z.r,fee=z.fee,limit=z.limit,tests=len(seen),statistics=stats,added=sorted(added),
              feasible_ids=sorted({i for dim,unk,items,ids,rest in cands for i in ids}),examples=examples,
              failed=failed,types=menu.types,primes=[65521,65519],seeds=[51713,51817],cpu_s=process_time()-tic)
    suffix=('windows-' if z.windows else '')+('screen' if z.screen else 'exact')
    file=COST/f'two-center-w{z.w}-r{z.r}-f{int(z.fee)}-d{z.limit}-{suffix}.json'
    check_stop();file.write_text(json.dumps(info,separators=(',',':'))+'\n','ascii')
    print('tests',len(seen),'new',len(added),'candidates',len(info['feasible_ids']),'positive',len(examples),'cpu',round(info['cpu_s'],2),flush=True)
if __name__=='__main__':main()
