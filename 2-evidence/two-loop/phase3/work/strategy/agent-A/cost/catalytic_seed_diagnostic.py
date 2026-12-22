"""Test whether separately counted paid seeds could unlock cheaper classical grade menus.

All optimistic prices are screening inputs only. Disabling a candidate is
monotone, allowing batch removal before paying for any actual new inventory.
"""
from collections import defaultdict,Counter
from functools import cache
from hashlib import sha256
from math import prod
from time import perf_counter,process_time
import argparse,json
from restricted_ward_profiles import (np,PRIMES,BothMenus,build,spectator_table,
    pack_table,capacity_table,central_bounds,prepare,COST,read,check_stop)
from priced_grade_search import count_grade,shapes,dimension
from price_root_profiles import price

EXTRA=COST/'additional-root-rates.jsonl'
def extras(m):
    ans={}
    if EXTRA.exists():
        for line in EXTRA.read_text('ascii').splitlines():
            x=json.loads(line);i=x['id'];assert x['q']==m.q[i] and x['word']==m.word[i]
            ans[i]=x['selected']
    return ans

class Search:
    def __init__(self,m,w,r,cap,opt):
        self.m=m;self.w=w;self.r=r;self.cap=cap;self.opt=opt
        self.types=sorted(m.types);old,known=m.history();self.original=np.asarray(m.conservative(old,known))[:,r-3]
        self.base=np.asarray(read(COST/'restricted-ward-profiles.json')['effective_prices'])[:,r-3]<=cap
        added=extras(m);self.known=known|set(added)
        for i,fees in added.items():self.base[i]|=fees[r-3]<=cap
        self.ids=[i for i,q in enumerate(m.q) if sum(q)==-2*w]
        self.floor=np.asarray(m.floor)[:,r-3]
        self.candidates=[i for i in self.ids if not self.base[i] and i not in self.known and
                         m.word[i].count('S')<=4 and (self.original[i]-opt.reach*(self.original[i]-self.floor[i]))<=cap]
        s,cls,meta=build(m,True,True);ind,ar,ir,hs,owner,ic,_=s
        sel=np.isin(owner[meta[:,0]],self.ids)
        arcsel=sel[ar];mapping=np.cumsum(sel)-1
        self.ar=mapping[ar[arcsel]];self.ir=ir[arcsel];self.hs=hs;self.owner=owner;self.ic=ic
        dim,_,sup=spectator_table(self.types);self.dim=dim
        _,good,_=pack_table(sup);self.pack,_=capacity_table(good)
        cent,_=central_bounds(self.types,65521);km,un=prepare(self.types,cent,meta,s,cls)
        self.km=km[sel];self.ind=ind[sel];self.cls=cls[sel]
        unA,unB,unC,uks,uslots=un;us=np.isin(owner[uslots],self.ids)
        self.unA=unA[us];self.unB=unB[us];self.unC=unC[us];self.uks=uks[us];self.uslots=uslots[us]
        self.pp=np.asarray(PRIMES,dtype=np.int64)
        groups=defaultdict(list)
        for i in self.ids:groups[tuple(sorted(4+q for q in m.q[i]))].append(i)
        self.raw=groups
        self.root={h:req for (ww,h),req in m.constraints.items() if ww==w}
        self.ss=[tuple(map(int,key.split(','))) for key in opt.only.split('/')] if opt.only else shapes(w)
        self.require=[]
        for s0 in self.ss:
            opts={}
            for method,hs in [('root',self.root),('nine',self.raw)]:
                opts[method]=[(h,c) for h in hs if (c:=count_grade(s0,h,method))]
            self.require.append((s0,dimension(s0),opts))
    def feasible(self,absent,cls,km):
        bad=absent[:,:,0].astype(np.uint8)+2*absent[:,:,1]
        rank=self.dim[cls,bad];idx=np.minimum(65536,self.pp[rank].prod(axis=1))
        return (rank.sum(axis=1)<=16)&(self.pack[idx]>=km)
    def close(self,more):
        mask=np.append(self.base,True);mask[list(more)]=True
        for _ in range(80):
            check_stop();no=~mask;vs=self.feasible(no[self.ind],self.cls,self.km)
            ii=np.zeros(self.ic,bool);np.logical_or.at(ii,self.ir,vs[self.ar]);sl=np.logical_and.reduceat(ii,self.hs)
            vu=self.feasible(no[self.unA]|no[self.unB],self.unC,self.uks);np.logical_or.at(sl,self.uslots,vu)
            new=mask.copy();np.logical_or.at(new,self.owner,sl)
            if np.array_equal(new,mask):return new
            mask=new
        raise ValueError('nonconvergence')
    def assess(self,more):
        mask=self.close(more);root=set();raw={h for h,ids in self.raw.items() if all(mask[i] for i in ids)}
        for h,constraints in self.root.items():
            anchors=self.m.anchor_sets[self.w,tuple(sorted(h))]
            if any(all(mask[i] for i in ids) for ids in anchors.values()) or all(any(mask[i] for i in ids) for ids in constraints):
                root.add(h)
        wins={'root':root,'nine':raw};miss=[]
        for sh,d,opts in self.require:
            if all(sum(c for h,c in vals if h in wins[mode])<d for mode,vals in opts.items()):miss.append(sh)
        return dict(missing=miss,profiles=int(mask[self.ids].sum()),root=len(root),nine=len(raw))

def main():
    ap=argparse.ArgumentParser();ap.add_argument('w',type=int);ap.add_argument('r',type=int);ap.add_argument('cap',type=float)
    ap.add_argument('--reach',type=float,default=1.,help='optimistic fraction of the bare-to-archived price gap');ap.add_argument('--only',default='');ap.add_argument('--shrink',action='store_true');ap.add_argument('--max-probes',type=int,default=90)
    ap.add_argument('--count',type=int,default=0);z=ap.parse_args();st=perf_counter();cpu=process_time()
    m=BothMenus();s=Search(m,z.w,z.r,z.cap,z)
    candidates=sorted(s.candidates,key=lambda i:(s.original[i]-.33*(s.original[i]-s.floor[i]),s.original[i],i))
    base=s.assess([]);opt=s.assess(candidates);probes=2
    print('base/optimistic',base,opt,'available',len(candidates),flush=True)
    good=lambda items:len(s.assess(items)['missing'])<=len(opt['missing'])
    packet=candidates.copy()
    if z.shrink and len(opt['missing'])<len(base['missing']):
        size=(len(packet)+1)//2
        while size and probes<z.max_probes:
            k=0
            while k<len(packet) and probes<z.max_probes:
                check_stop();j=max(0,len(packet)-k-size);end=len(packet)-k
                test=packet[:j]+packet[end:];probes+=1
                if good(test):packet=test
                else:k+=size
            size//=2
        print('packet',len(packet),'checks',probes,'ids',packet[:30],flush=True)
    else:packet=[]
    checked=[]
    for i in packet[:z.count]:
        check_stop();out=price(m.word[i],tuple(m.q[i]));fees=[v['selected'] for v in out['summary']]
        row=dict(id=i,word=m.word[i],q=m.q[i],selected=fees,signatures=out['signatures'],placements=out['placements'],
                 elapsed_s=out['elapsed_s'])
        with EXTRA.open('a',encoding='ascii') as dest:dest.write(json.dumps(row,separators=(',',':'))+'\n')
        checked.append([i,fees[z.r-3],fees[z.r-3]<=z.cap])
    result=dict(w=z.w,r=z.r,cap=z.cap,reach=z.reach,only=z.only,base=base,optimistic=opt,total_candidates=len(candidates),
                optimistic_packet=[[i,s.original[i],s.floor[i]] for i in packet],checked=checked,probes=probes,
                elapsed_s=perf_counter()-st,cpu_s=process_time()-cpu)
    tag=sha256((z.only+str(z.cap)+str(z.reach)+str(len(s.known))).encode()).hexdigest()[:10]
    check_stop();(COST/f'candidate-seeds-w{z.w}-r{z.r}-{tag}.json').write_text(json.dumps(result,separators=(',',':'))+'\n','ascii')
if __name__=='__main__':main()
