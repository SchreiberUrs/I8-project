"""Classical Ward closure with a restricted space of central supercharges.

A cube coordinate used by two nuisance row spaces fixes both coefficients
there. A coordinate used once can still attain any central value. We use
two independently disjoint packs and average the relative Weyl rotation.
"""
from functools import cache
from itertools import combinations, permutations
from math import prod
from time import perf_counter, process_time
import json
from coherent_ward_profiles import (np, WEIGHTS, PRIMES, physical_blocks,
    leg_masks, BothMenus, build, spectator_table, pack_table, read, COST, check_stop)
from flint import nmod_mat

def capacity_table(good):
    good={tuple(p) for p in good}
    arr=np.zeros(65537,np.uint8)
    proofs={}
    def visit(p,left,least):
        cap=0; choice=None
        if p in good:
            cap=8;choice=(p,())
        else:
            for mask in range(1<<(max(len(p)-1,0))):
                a=tuple(x for i,x in enumerate(p) if mask>>i&1)
                b=tuple(x for i,x in enumerate(p) if not mask>>i&1)
                if a in good and b in good:
                    dim=8-(sum(a)*sum(b))//8
                    if dim>cap:cap=dim;choice=(a,b)
        arr[prod(PRIMES[r] for r in p)]=cap
        if p:proofs[','.join(map(str,p))]=(cap,choice)
        if len(p)<8:
            for k in range(least,min(8,left)+1):visit(p+(k,),left-k,k)
    visit((),16,1)
    for key,(c,_) in proofs.items():
        ranks=list(map(int,key.split(',')))
        for j in range(len(ranks)):
            other=ranks.copy();other[j]-=1
            assert arr[prod(PRIMES[k] for k in other)]>=c
    return arr,proofs

def central_bounds(types,p):
    perms=[tuple(WEIGHTS.index(tuple(w[i]*s for i,s in zip(perm,sg))) for w in WEIGHTS)
           for perm in permutations(range(3)) for sg in WEIGHTS]
    reps=sorted({min(sum(1<<g[j] for j in range(8) if m>>j&1) for g in perms) for m in range(256)})
    out={};receipt={}
    for k,(f,q) in enumerate(types):
        d=4-q;ms=leg_masks(d);bs,_=physical_blocks(d,p)
        source=np.column_stack([a for _,f0,a in bs if f0==f])
        for delta in (-1,1):
            e=d-delta
            if not 0<=e<=8:continue
            em=leg_masks(e);ix={x:i for i,x in enumerate(em)}
            ops=[]
            for j in range(8):
                a=np.zeros((len(em),source.shape[1]),dtype=np.int64)
                for i,m in enumerate(ms):
                    if bool(m&(1<<j))!=(delta==1):continue
                    a[ix[m^(1<<j)]]=(-1)**((m&((1<<j)-1)).bit_count())*source[i]
                ops.append(a%p)
            ranks={0:0}
            for mask in reps:
                if mask:
                    op=np.column_stack([a for j,a in enumerate(ops) if mask>>j&1])
                    ranks[mask]=nmod_mat(op.tolist(),p).rank()
            threshold=next((u for u in range(1,9) if all(r==len(em) for m,r in ranks.items() if m.bit_count()>=u)),8)
            if source.shape[1]==len(ms):
                assert threshold==(e+1 if delta==1 else 9-e)
            out[k,delta]=threshold
            receipt[str((f,q,delta))]=dict(k=threshold,full_grade=len(em),ranks=ranks)
    return out,receipt

def threshold(v,indices,classes,dims,pack,kmin,pairs=None):
    result=np.empty(len(indices),np.float64)
    pp=np.asarray(PRIMES,dtype=np.int64)
    for i in range(0,len(indices),18000):
        s=slice(i,i+18000)
        if pairs is None:rhs=v[indices[s]]
        else:rhs=np.maximum(v[indices[s]],v[pairs[s]])
        cls=classes[s];ks=kmin[s]
        n=len(rhs);rows=np.arange(n)
        fees=np.sort(np.concatenate([np.zeros((n,1)),rhs.reshape(n,16)],axis=1),axis=1)
        lo=np.zeros(n,int);hi=np.full(n,16,int)
        for _ in range(5):
            mid=(lo+hi)//2;cap=fees[rows,mid,None]
            bad=(rhs[:,:,0]>cap).astype(np.uint8)+2*(rhs[:,:,1]>cap)
            ranks=dims[cls,bad];codes=np.minimum(65536,pp[ranks].prod(axis=1))
            ok=(ranks.sum(axis=1)<=16)&(pack[codes]>=ks)
            hi=np.where(ok,mid,hi);lo=np.where(ok,lo,mid+1)
        assert np.array_equal(lo,hi)
        result[s]=fees[rows,lo]
    return result

def prepare(types,central,meta,system,cl):
    groups={}
    km=[]
    for i,(slot,t,s) in enumerate(meta):
        d=types[t][1]-types[s][1]
        km.append(central[s,d]);groups.setdefault((slot,d),[]).append(i)
    aa=[];bb=[];ks=[];slots=[]
    for (slot,d),rows in groups.items():
        if len(rows)<2:continue
        assert len(rows)==2
        a,b=rows;ta,sa=meta[a,1:];tb,sb=meta[b,1:]
        assert ta==tb and {types[sa][0],types[sb][0]}=={'H','C'} and types[sa][1]==types[sb][1]
        assert np.array_equal(cl[a],cl[b])
        e=4-types[ta][1];aa.append(a);bb.append(b);ks.append(e+1 if d==1 else 9-e);slots.append(slot)
    n=system[0];return np.array(km), (n[aa],n[bb],cl[aa],np.array(ks),np.array(slots))

def solve(values,system,classes,dims,cap,kmin,union):
    n,ar,ir,heads,owners,ic,_=system
    a,b,c,ks,slots=union
    v=np.append(values,0.);h=[]
    for it in range(75):
        check_stop()
        bounds=threshold(v,n,classes,dims,cap,kmin)
        irs=np.full(ic,np.inf);np.minimum.at(irs,ir,bounds[ar])
        sv=np.maximum.reduceat(irs,heads)
        combined=threshold(v,a,c,dims,cap,ks,b)
        np.minimum.at(sv,slots,combined)
        nv=v.copy();np.minimum.at(nv,owners,sv)
        h.append(int(np.count_nonzero(nv<v)))
        if not h[-1]:break
        v=nv
    else:raise RuntimeError('fixed point failed')
    return v[:-1],h

def main():
    st=perf_counter();tic=process_time();m=BothMenus();types=sorted(m.types)
    coherent=read(COST/'coherent-ward-profiles.json')
    dim,detail,sups=spectator_table(types);pack,good,_=pack_table(sups)
    cap,proof=capacity_table(good)
    cent,records=central_bounds(types,65521);c2,r2=central_bounds(types,1009)
    assert cent==c2 and records==r2
    sys0,cl,meta=build(m,True,True);km,union=prepare(types,cent,meta,sys0,cl)
    print('central minima',cent,'partition counts',len(proof),'union groups',len(union[-1]),flush=True)
    old=np.asarray(coherent['effective_prices']);new=old.copy();hist={}
    for j in range(4):
        v,h=solve(new[:,j],sys0,cl,dim,cap,km,union);hist[j+3]=h;new[:,j]=v
        assert np.all(new[:,j]<=old[:,j])
        print('r',j+3,'changes',sum(h),h,'CPU',round(process_time()-tic,2),flush=True)
    assert np.array_equal(old[:,3],old[:,4]);new[:,4]=new[:,3]
    from certify_nine_grade_menus import checked_menus
    vals=new.tolist();menus=checked_menus(m,vals);rows=[]
    for (w,r),(o,_) in m.family.items():
        best=m.evaluate(w,r,vals)[0]
        for z in menus:
            if w==z['w']:best=min(best,z['rates'][r-3])
        rows.append([w,r,o,best])
        if w<=4 and r<=6:print('tariff',w,r,round(best),flush=True)
    out=dict(central_ranks=records,partition_witnesses=proof,rounds=hist,rows=rows,
             effective_prices=vals,known_profiles=coherent['known_profiles'],
             union_candidates=len(union[-1]),elapsed_s=perf_counter()-st,cpu_s=process_time()-tic)
    check_stop()
    (COST/'restricted-ward-profiles.json').write_text(json.dumps(out,separators=(',',':'))+'\n',encoding='ascii')
if __name__=='__main__':main()
