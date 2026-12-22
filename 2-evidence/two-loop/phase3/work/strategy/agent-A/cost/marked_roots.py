"""Compile the unmarked remainder separately for each complete classical root touching selected external labels."""
from collections import Counter,defaultdict
from functools import cache
from itertools import combinations,product
from time import process_time
from hashlib import sha256
import argparse,json
import numpy as np
from price_root_profiles import COST,ULTRA,read,check_stop,encode,decode,partitions,parents,possible_types,phase_data,signatures
from uniform_root_prices import canonical,pack,unpack
from occupied_flow_prices import run,collaps
from ghost_extreme_flow import compileall,kernel
from normal_population import merged
from bench_b21_join import single_core

def engines(stationary=False):
    old,ext,norm,cut,_=compileall(True);folder=COST/'marked-roots-pilot';folder.mkdir(exist_ok=True)
    def make(x,name):
        s=x.with_suffix('.cs').read_text();needle='(m&frozen)==0 && pop[m]<=n-2'
        assert s.count(needle)==1
        s=s.replace(needle,'(m&frozen)==0 && (pop[m]<=n-2 || (pop[m]==n-1 && ((full^m)&off)!=0))')
        return kernel(folder,name,s),sha256(s.encode()).hexdigest()
    o,_=make(old,'MarkedControl')
    if stationary:
        from vector_ghost_counts import build_vector
        _,_,norm,_,_=build_vector(True)
    e,d=make(norm,'MarkedStationary' if stationary else 'MarkedNormal');return folder,o,e,d

class Inventory:
    def __init__(self,word,qs):
        self.word=word;self.qs=tuple(qs);self.n=len(word);self.full=(1<<len(word))-1
        self.base=[encode('HCS'.index(s),q,0) for s,q in zip(word,qs)]
        charge=[0]*(self.full+1);species=[()]*(self.full+1);opts=[()]*(self.full+1)
        for m in range(1,self.full+1):
            bit=m&-m;i=bit.bit_length()-1;charge[m]=charge[m^bit]+qs[i]
            if m==bit:species[m]=('HCS'.index(word[i]),)
            elif m.bit_count()<=len(word)-2:
                allow=set(possible_types(charge[m]));hit=set()
                for p in partitions(m):
                    if len(p)<2 or any(not species[b] for b in p):continue
                    for f in product(*(species[b] for b in p)):hit.update(parents(f.count(0),f.count(1),f.count(2)))
                    if allow<=hit:break
                species[m]=tuple(sorted(allow&hit))
            opts[m]=tuple(encode(f,charge[m],int(m!=bit)) for f in species[m])
        self.opts=opts
    @cache
    def residual(self,m):
        out=Counter()
        for p in partitions(m):
            if any(not self.opts[b] for b in p):continue
            for x in product(*(self.opts[b] for b in p)):out[tuple(sorted(x))]+=1
        return out
    def branch(self,mark):
        grouped={};full=self.full
        def step(rem,need,fixed):
            if need:
                bit=need&-need;avail=rem^bit;u=avail
                while True:
                    b=u|bit
                    for x in self.opts[b]:step(rem^b,need&~b,fixed+(x,))
                    if not u:break
                    u=(u-1)&avail
                return
            state=tuple(sorted([(x,1) for x in fixed]+[(b,0) for i,b in enumerate(self.base) if rem>>i&1]))
            if len(state)<2:return
            g=grouped.setdefault(state,[0,Counter()]);g[0]+=1
            for tail,c in self.residual(rem).items():
                if len(fixed)+len(tail)>=2:g[1][pack(canonical(sorted(fixed+tail)))]+=c
        step(full,mark,());return grouped

def main():
    ap=argparse.ArgumentParser();ap.add_argument('label');ap.add_argument('ids',type=int,nargs='+')
    ap.add_argument('--depth',type=int,default=1);ap.add_argument('--cap',type=int,default=200);ap.add_argument('--max-masks',type=int,default=60)
    z=ap.parse_args();assert z.label.isalnum() and 0<=z.depth<=3 and 1<=z.cap<=500
    single_core();check_stop();st=process_time();folder,old,norm,digest=engines();raw,stats=merged('bare')
    archive=read(ULTRA/'simplex-global-profile-price-02468.json')['rows'];_,phase,g=phase_data()
    @cache
    def rate(n):
        k=str(max(4,n+n%2));return np.array([[phase[r][k]['physical']]*12+[phase[r][k]['FP']]*12+[g[k]] for r in range(4)])
    @cache
    def bytecost(k):return rate(len(unpack(k)))*np.array(raw[k])
    file=folder/('symbols-'+digest[:14]+'.jsonl');cached={}
    if file.exists():
        for l in file.read_text().splitlines():
            key,v=json.loads(l);cached[tuple(map(tuple,key))]=v
    cpu=0;records=[]
    for i in z.ids:
        _,h,q,_,b,c=archive[i];word=''.join(s*n for s,n in zip('HCS',map(int,h.split(','))));inv=Inventory(word,q)
        base=Counter()
        for key,v in signatures(word,tuple(q)).items():base[pack(canonical(key))]+=v
        assert all(k in raw for k in base)
        masks={}
        for cc in combinations(range(9),z.depth):
            key=tuple(sorted((word[j],q[j]) for j in cc));masks.setdefault(key,sum(1<<j for j in cc))
        offers=[];best=None;winners=None
        for mask in list(masks.values())[:z.max_masks]:
            check_stop();by=inv.branch(mask);agg=Counter()
            for _,(mult,dist) in by.items():agg.update(dist)
            assert agg==base,(i,mask,len(agg),len(base));todo=[k for k in by if k not in cached]
            for a in range(0,len(todo),80):
                check_stop();batch=todo[a:a+80];lines=[]
                for ix,k in enumerate(batch):
                    xs=[decode(x) for x,s in k];w=''.join('HCS'[f] for f,v,o in xs)
                    fz=sum(s<<j for j,(x,s) in enumerate(k));off=sum(o<<j for j,(f,q0,o) in enumerate(xs))
                    lines.append(f"{ix} {w} dressed_{fz} tight {off} "+','.join(str(v) for f,v,o in xs))
                vals,t=run(norm,folder,'marked',lines,35);ref,t2=run(old,folder,'control',lines,35);cpu+=t+t2
                with file.open('a',encoding='ascii') as fp:
                    for k,v,o in zip(batch,vals,ref):
                        for j in (1,13,24):v[j]=o[j]
                        assert all(x<=y for x,y in zip(v,o))
                        cached[k]=v;fp.write(json.dumps([k,v],separators=(',',':'))+'\n')
                if cpu>=z.cap:break
            if any(k not in cached for k in by):break
            selected=np.zeros((4,25));pure=np.zeros((4,25));separ=np.zeros((4,25));improved=0
            for k,(mult,dist) in by.items():
                comp=mult*np.array(cached[k])*rate(len(k))
                exp=sum((n*bytecost(key) for key,n in dist.items()),np.zeros((4,25)))
                m=np.minimum(comp,exp);selected+=m;pure+=comp;separ+=exp;improved+=np.any(comp+1<exp)
                if len(k)==9 and all(s==0 for _,s in k):assert all(x<=y for x,y in zip(collaps(cached[k]),c))
            oldexp=sum((n*bytecost(k) for k,n in base.items()),np.zeros((4,25)))
            assert np.allclose(separ,oldexp,atol=.002,rtol=1e-12)
            if best is None:best=selected.copy();winners=np.full((4,25),mask)
            else:
                cheaper=selected<best;winners=np.where(cheaper,mask,winners);best=np.minimum(best,selected)
            offers.append(dict(mark=mask,root_branches=sum(v[0] for v in by.values()),symbols=len(by),placements=sum(base.values()),
                     choices_with_compiled_savings=int(improved),compiled=pure.sum(axis=1).tolist(),hybrid=selected.sum(axis=1).tolist()))
            if cpu>=z.cap:break
        if best is not None:
            records.append(dict(id=i,word=word,charges=q,cells=best.tolist(),selected=best.sum(axis=1).tolist(),
                 winners=winners.tolist(),offers=offers))
            print(i,word,'mark masks',len(offers),'new portfolio',list(map(round,best.sum(axis=1))),'CPU',round(cpu,2),flush=True)
        check_stop();(folder/('prices-'+z.label+'.json')).write_text(json.dumps(dict(rows=records,native_cpu_s=cpu,
                    python_cpu_s=process_time()-st,depth=z.depth,normal_input=stats,source=digest),separators=(',',':'))+'\n','ascii')
        if cpu>=z.cap:break
if __name__=='__main__':main()
