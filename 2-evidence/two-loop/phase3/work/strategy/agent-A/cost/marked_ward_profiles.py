"""Classical profile implication with one explicitly marked slot irreducible.

A nuisance term only needs every component actually hit by the spectator
variation. A vanishing irreducible with all other legs free can supply that
term before the other components of its physical field are determined.
"""
from collections import defaultdict
from time import perf_counter,process_time
import json
from coherent_ward_profiles import (np,PRIMES,physical_blocks,leg_masks,generators,
    qmatrix,fmpq_mat,pack_table,BothMenus,COST,check_stop,read,build)
from restricted_ward_profiles import capacity_table,central_bounds,prepare
from flint import nmod_mat

def irreducible_operators(types):
    tab=np.zeros((len(types)*2,16),np.uint8);details={};sup={0};outputs=[]
    for ti,(field,q) in enumerate(types):
        d=4-q
        for pos,delta in enumerate((-1,1)):
            e=d-delta
            if not 0<=e<=8:outputs.append([]);continue
            bi,_=physical_blocks(d,65521);bo,_=physical_blocks(e,65521)
            labels=[ir for ir,_,a in bo for _ in range(a.shape[1])];outnames=[ir for ir,_,_ in bo]
            outputs.append([(f,4-e,ir) for ir,f,_ in bo])
            ix={m:j for j,m in enumerate(leg_masks(e))}
            inv=qmatrix(np.column_stack([b for _,_,b in bo])).inv()
            for ir,f,b in bi:
                if f!=field:continue
                h=b[:,0];assert all(not np.any(g@h) for g in generators(d))
                a=np.zeros((len(ix),8),dtype=np.int64)
                for j in range(8):
                    for i,m in enumerate(leg_masks(d)):
                        if bool(m&(1<<j))!=(delta==1):continue
                        a[ix[m^(1<<j)],j]+=(-1)**((m&((1<<j)-1)).bit_count())*h[i]
                y=(inv*qmatrix(a)).tolist()
                for sub in range(1<<len(bo)):
                    bad={v for j,v in enumerate(outnames) if sub>>j&1}
                    rows=[row for name,row in zip(labels,y) if name in bad]
                    mask=sum(1<<j for j in range(8) if any(row[j] for row in rows))
                    assert (fmpq_mat(rows).rank() if rows else 0)==mask.bit_count()
                    key=2*ti+pos;tab[key,sub]=max(int(tab[key,sub]),mask.bit_count())
                    details[str((field,q,delta,ir,sub))]=mask;sup.add(mask)
    return tab,details,sup,outputs

def marked_ix(m,types,sys0,cl,outputs,meta):
    n,ar,ir,heads,owners,ic,_=sys0
    start=np.full((len(m.q),len(types)),-1,np.int32);ix={t:i for i,t in enumerate(types)}
    # The same sorted slot enumeration as build. Every copy of a type is
    # covered by renaming physical external labels in the dictionary.
    rows=np.unique(meta[:,:2],axis=0)
    assert np.array_equal(rows[:,0],np.arange(len(heads)))
    start[owners,rows[:,1]]=heads
    tt={}
    for ti,(f,q) in enumerate(types):
        bs,_=physical_blocks(4-q,65521)
        tt[ti]=[ir0 for ir0,s,b in bs if s==f]
    aligned=np.full((*cl.shape,4),ic,np.int32)
    for k,cols in enumerate(outputs):
        if not cols:continue
        rr,jj=np.where(cl==k)
        fields=sorted({f for f,q,ir0 in cols})
        for pos,(f,q,ir0) in enumerate(cols):
            matched=n[rr,jj,fields.index(f)];t=ix[f,q]
            assert np.all(start[matched,t]>=0)
            aligned[rr,jj,pos]=start[matched,t]+tt[t].index(ir0)
    irslot=np.repeat(np.arange(len(heads)),np.diff(np.r_[heads,ic]))
    return aligned,rows,irslot

def threshold(v,n,cls,dim,tab,ks,alt=None):
    out=np.empty(len(n));pp=np.asarray(PRIMES,dtype=np.int64)
    for k in range(0,len(n),10000):
        s=slice(k,k+10000);rhs=v[n[s]]
        if alt is not None:rhs=np.maximum(rhs,v[alt[s]])
        # Only distinct actually occurring prices matter. The padded sentinel
        # is zero, so it can never activate a bad output component.
        size=len(rhs);row=np.arange(size)
        prices=np.sort(np.concatenate([np.zeros((size,1)),rhs.reshape(size,32)],axis=1),axis=1)
        hi=np.full(size,32,int);lo=np.zeros(size,int)
        for _ in range(6):
            md=(lo+hi)//2;cap=prices[row,md,None]
            bad=np.zeros((size,8),np.uint8)
            for b in range(4):bad|=(rhs[:,:,b]>cap).astype(np.uint8)<<b
            ranks=dim[cls[s],bad];codes=np.minimum(65536,pp[ranks].prod(axis=1))
            ok=(ranks.sum(axis=1)<=16)&(tab[codes]>=ks[s])
            hi=np.where(ok,md,hi);lo=np.where(ok,lo,md+1)
        assert np.array_equal(lo,hi);out[s]=prices[row,lo]
    return out

def main():
    st=perf_counter();cpu=process_time();m=BothMenus();types=sorted(m.types)
    source=read(COST/'restricted-ward-profiles.json');old=np.asarray(source['effective_prices'])
    system,cl,meta=build(m,True,True);n,ar,ir,heads,owners,ic,_=system
    dim,detail,sup,op=irreducible_operators(types);_,good,bad=pack_table(sup);tab,proof=capacity_table(good)
    cent,_=central_bounds(types,65521)
    km,ignored=prepare(types,cent,meta,system,cl);del ignored
    marked,rows,irslot=marked_ix(m,types,system,cl,op,meta)
    g=defaultdict(list)
    for i,(slot,t,s) in enumerate(meta):g[slot,types[t][1]-types[s][1]].append(i)
    aa=[];bb=[];ks=[];ss=[]
    for (slot,d),indices in g.items():
        if len(indices)!=2:continue
        a,b=indices;aa.append(a);bb.append(b);ss.append(slot)
        e=4-types[meta[a,1]][1];ks.append(e+1 if d==1 else 9-e)
    unA,unB,unC=marked[aa],marked[bb],cl[aa];ks=np.array(ks);ss=np.array(ss)
    del aa,bb,g
    new=old.copy();byrank={};extra=[]
    for j in range(4):
        v=np.append(old[owners[irslot],j],0.);pf=old[:,j].copy();hist=[]
        for it in range(100):
            check_stop();bd=threshold(v,marked,cl,dim,tab,km)
            nv=v.copy();np.minimum.at(nv,ir,bd[ar])
            cb=threshold(v,unA,unC,dim,tab,ks,unB)
            u=np.full(len(heads),np.inf);np.minimum.at(u,ss,cb)
            nv[:-1]=np.minimum(nv[:-1],u[irslot])
            sv=np.maximum.reduceat(nv[:-1],heads)
            nf=pf.copy();np.minimum.at(nf,owners,sv)
            nv[:-1]=np.minimum(nv[:-1],nf[owners[irslot]])
            ch=int(np.count_nonzero(nv<v));hist.append((ch,int(np.count_nonzero(nf<pf))))
            v=nv;pf=nf
            if not ch:break
        else:raise RuntimeError('iteration limit')
        assert np.all(pf<=old[:,j]);new[:,j]=pf;byrank[j+3]=hist
        # Store the effective partial tariffs for other classical certificates.
        extra.append(v[:-1].copy())
        print('r',j+3,'rounds',len(hist),'changed final',int(np.count_nonzero(pf<old[:,j])),'CPU',round(process_time()-cpu,1),flush=True)
    new[:,4]=new[:,3]
    from certify_nine_grade_menus import checked_menus
    vs=new.tolist();menus=checked_menus(m,vs);records=[]
    for (w,r),(o,_) in m.family.items():
        cost=m.evaluate(w,r,vs)[0]
        for z in menus:
            if w==z['w']:cost=min(cost,z['rates'][r-3])
        records.append([w,r,o,cost])
        if w<=4 and r<=6:print('tariff',w,r,round(cost),flush=True)
    out=dict(effective_prices=vs,known_profiles=source['known_profiles'],rows=records,rounds=byrank,
             local_projection_masks=detail,good_partitions=good,excluded_partitions=bad,
             target_irreps=ic,partially_cheaper=[int(np.count_nonzero(v<new[owners[irslot],j])) for j,v in enumerate(extra)],
             elapsed_s=perf_counter()-st,cpu_s=process_time()-cpu)
    check_stop();np.savez_compressed(COST/'marked-ward-irrep-prices.npz',prices=np.column_stack(extra),heads=heads,owners=owners,
                                     target_types=rows[:,1],irslot=irslot)
    (COST/'marked-ward-profiles.json').write_text(json.dumps(out,separators=(',',':'))+'\n',encoding='ascii')
if __name__=='__main__':main()
