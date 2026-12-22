"""Two complementary supercharge actions on the same eight coherent spectators.
If a surviving creation direction pairs nontrivially with a surviving deletion
direction, their two central images span the full target exterior degree.
"""
from ast import literal_eval
from collections import defaultdict,Counter
from functools import cache
from itertools import permutations
from math import prod
from time import process_time
import argparse,json
from coherent_ward_profiles import WEIGHTS,np,COST,read,check_stop,BothMenus
from ward_profile_closure import build
from restricted_ward_profiles import spectator_table,pack_table,capacity_table,central_bounds,prepare,PRIMES

PERMS=tuple(tuple(WEIGHTS.index(tuple(w[i]*s for i,s in zip(p,sg))) for w in WEIGHTS)
            for p in permutations(range(3)) for sg in WEIGHTS)
ROT=tuple(tuple(sum(1<<p[i] for i in range(8) if m>>i&1) for m in range(256)) for p in PERMS)

@cache
def orbit(code):
    a,b=divmod(code,256)
    return tuple(sorted({r[a]*256+r[b] for r in ROT}))

def spectables(types):
    m=read(COST/'coherent-ward-profiles.json')['verified_local_masks']
    full=defaultdict(int);irs=defaultdict(set)
    for key,v in m.items():
        f,q,ir,d,outputs=literal_eval(key);full[f,q,ir,d,tuple(outputs)]=v;irs[f,q].add(ir)
    tbl=np.zeros((len(types),4,4),np.int64)
    for i,(f,q) in enumerate(types):
        for left in range(4):
            for right in range(4):
                z=[]
                for d,s in ((-1,left),(1,right)):
                    fields=sorted({fa for fa,qa in types if qa==q+d})
                    bad=tuple(t for k,t in enumerate(fields) if s>>k&1)
                    o=0
                    for ir in irs[f,q]:o|=full[f,q,ir,d,bad]
                    z.append(o)
                tbl[i,left,right]=min(orbit(256*z[0]+z[1]))
    return tbl

def witness(signature,limit=400):
    items=sorted((x for x in signature if x),key=lambda x:(-x.bit_count(),len(orbit(x)),x))
    ca=sum((x>>8).bit_count() for x in items);cb=sum((x&255).bit_count() for x in items)
    if max(ca,cb)>15:return None
    visits=0
    def visit(ix,used1,dbl1,used2,dbl2):
        nonlocal visits
        if ix==len(items):return ()
        if visits>=limit:return None
        visits+=1
        for v in (orbit(items[ix]) if ix else (items[ix],)):
            a,b=divmod(v,256)
            if a&dbl1 or b&dbl2:continue
            d1=dbl1|(used1&a);d2=dbl2|(used2&b)
            if (d1|d2)==255:continue
            tail=visit(ix+1,used1|a,d1,used2|b,d2)
            if tail is not None:return (v,)+tail
        return None
    out=visit(0,0,0,0,0)
    if out is not None:
        assert all(v in orbit(t) for v,t in zip(out,items))
        n=[[sum(bool((v>>s)&(1<<i)) for v in out) for i in range(8)] for s in (8,0)]
        assert max(n[0]+n[1])<=2 and any(max(a,b)<=1 for a,b in zip(*n))
    return out

def make(m,w):
    types=sorted(m.types);byq={q:[i for i,(f,r) in enumerate(types) if r==q] for q in range(-4,5)}
    ix={t:i for i,t in enumerate(types)};code=[1<<(4*i) for i in range(len(types))]
    wk=[];indices={}
    for i,(ww,qq) in enumerate(zip(m.word,m.q)):
        if sum(qq)!=-2*w:continue
        p=tuple(sorted(ix[t] for t in zip(ww,qq)));wk.append((i,p));indices[sum(code[k] for k in p)]=i
    if not wk:raise ValueError(('empty signed weight',w))
    groups={}
    for i,p in wk:
        for k in set(p):
            q=types[k][1]
            if abs(q)>=4:continue
            l=list(p);l.remove(k);g=tuple(l),q
            groups.setdefault(g,[]).append(i)
    G=len(groups);sent=len(m.q)
    n=np.full((G,2,8,2,2),sent,np.int32);classes=np.empty((G,8),np.int32)
    heads=np.full((G,2),sent,np.int32)
    for row,((rest,q),head) in enumerate(groups.items()):
        total=sum(code[i] for i in rest);classes[row]=rest;heads[row,:len(head)]=head
        for di,d in enumerate((-1,1)):
            for j,sp in enumerate(rest):
                for o,new in enumerate(byq.get(types[sp][1]+d,())):
                    for h,src in enumerate(byq[q-d]):
                        n[row,di,j,o,h]=indices[total-code[sp]+code[new]+code[src]]
    return types,n,classes,heads,np.array([i for i,p in wk])

class Single:
    def __init__(self,m):
        types=sorted(m.types);system,self.cl,meta=build(m,True,True)
        self.n,self.ar,self.ir,self.hs,self.owner,self.ic,_=system
        self.dim,_,sup=spectator_table(types);_,good,_=pack_table(sup)
        self.pack,_=capacity_table(good);cent,_=central_bounds(types,65521)
        self.k,self.un=prepare(types,cent,meta,system,self.cl)
    def step(self,v):
        pp=np.array(PRIMES,np.int64);notv=~v
        def valid(bad,cl,k):
            r=self.dim[cl,bad[:,:,0].astype(np.uint8)+2*bad[:,:,1]]
            code=np.minimum(65536,pp[r].prod(axis=1))
            return (r.sum(axis=1)<=16)&(self.pack[code]>=k)
        k=valid(notv[self.n],self.cl,self.k);ir=np.zeros(self.ic,bool)
        np.logical_or.at(ir,self.ir,k[self.ar]);slots=np.logical_and.reduceat(ir,self.hs)
        a,b,c,ks,sl=self.un;u=valid(notv[a]|notv[b],c,ks)
        np.logical_or.at(slots,sl,u)
        new=v.copy();np.logical_or.at(new,self.owner,slots)
        return new

def run():
    ap=argparse.ArgumentParser();ap.add_argument('w',type=int);ap.add_argument('rank',type=int)
    ap.add_argument('fee',type=float);ap.add_argument('--single',action='store_true');ap.add_argument('--limit',type=int,default=400)
    o=ap.parse_args();tic=process_time();m=BothMenus();types,n,cl,heads,ix=make(m,o.w)
    tbl=spectables(types);single=Single(m) if o.single else None
    source=read(COST/'seeded-ward-profiles.json')['effective_prices']
    v=np.array([p[o.rank-3]<=o.fee for p in source]+[True]);initial=v.copy()
    won={};tested=set();hist=[];examples=[]
    bits=np.array([x.bit_count() for x in range(256)],np.uint8)
    for it in range(60):
        check_stop()
        rr=np.where(~v[heads].all(axis=1))[0]
        bad=(~v[n[rr]]).any(axis=-1)
        idx=bad[:,:,:,0].astype(np.uint8)+2*bad[:,:,:,1]
        codes=tbl[cl[rr],idx[:,0],idx[:,1]]
        keep=(bits[codes>>8].sum(axis=1)<=15)&(bits[codes&255].sum(axis=1)<=15)
        codes.sort(axis=1);rows=rr[keep];uk,which=np.unique(codes[keep],axis=0,return_inverse=True)
        ok=np.zeros(len(uk),bool)
        for j,sig in enumerate(uk):
            sig=tuple(int(x) for x in sig if x)
            if j%200==0:check_stop()
            if sig not in tested:
                tested.add(sig);a=witness(sig,o.limit)
                if a is not None:won[sig]=a
            ok[j]=sig in won
        new=v.copy();new[heads[rows[ok[which]]].ravel()]=True
        x=int((new!=v).sum())
        if single is not None:new=single.step(new)
        y=int((new!=v).sum())-x;hist.append((x,y))
        if it==0:
            sel=rows[ok[which]]
            for r in sel[:10]:examples.append(dict(head=heads[r].tolist(),spectators=cl[r].tolist()))
        v=new;print('round',it,x,y,'distinct signatures',len(tested),'CPU',round(process_time()-tic,2),flush=True)
        if x+y==0:break
    else:raise RuntimeError('iteration limit')
    ids=np.where(v[:-1]&~initial[:-1])[0].tolist()
    assert not set(ids)-set(ix)
    out=dict(w=o.w,rank=o.rank,fee=o.fee,scope='both full source grades, both signs, same eight spectators',
        single=o.single,before=int(initial[ix].sum()),after=int(v[ix].sum()),ids=ids,history=hist,
        signatures=len(tested),witnesses=[[s,a] for s,a in won.items()],examples=examples,cpu_s=process_time()-tic)
    check_stop();name=f'clifford-closure-w{o.w}-r{o.rank}-f{int(o.fee)}'+('-full' if o.single else '')+'.json'
    (COST/name).write_text(json.dumps(out,separators=(',',':'))+'\n',encoding='ascii')
    print('total',len(ids),'previous',out['before'],'now',out['after'],'cpu',out['cpu_s'])
if __name__=='__main__':run()
