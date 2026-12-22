"""Pointwise classical Ward separation with coherent spectator polarizations.

At fixed spectator states the bad part of each charge variation is a linear
map on the eight flavours. Independent row spaces let the second global
spinor coefficient suppress them all for any chosen central charge.
"""
from array import array
from collections import defaultdict
from functools import cache
from itertools import permutations,product
from math import prod
from time import perf_counter,process_time
import json
from ward_profile_closure import (np, physical_blocks, leg_masks, BothMenus,
                                  COST, check_stop, read, build)
from ward_physical_fock import generators, WEIGHTS
from flint import fmpq_mat

PRIMES=(1,2,3,5,7,11,13,17,19)
def qmatrix(a):
    return fmpq_mat(a.tolist())

def spectator_table(types):
    tables=np.zeros((len(types)*2,4),np.uint8)
    rank_by={};supports=set()
    for ti,(field,q) in enumerate(types):
        d=4-q
        for pos,delta in enumerate((-1,1)):
            e=d-delta
            if e<0 or e>8:continue
            bi,ignored=physical_blocks(d,65521);bo,_=physical_blocks(e,65521)
            idx={m:k for k,m in enumerate(leg_masks(e))}
            underlying=np.column_stack([a for _,_,a in bo]);inverse=qmatrix(underlying).inv()
            out_fields=sorted({f for _,f,_ in bo});labels=[f for _,f,a in bo for _ in range(a.shape[1])]
            for ir,f,b in bi:
                if f!=field:continue
                h=b[:,0]
                assert all(not np.any(g@h) for g in generators(d))
                variation=np.zeros((len(idx),8),dtype=np.int64)
                for j in range(8):
                    for i,m in enumerate(leg_masks(d)):
                        if bool(m&(1<<j))!=(delta==1):continue
                        variation[idx[m^(1<<j)],j]+=(-1)**((m&((1<<j)-1)).bit_count())*h[i]
                rows=(inverse*qmatrix(variation)).tolist()
                for subset in (1,2,3):
                    bad={f for j,f in enumerate(out_fields) if subset&(1<<j)}
                    pick=[row for row,f in zip(rows,labels) if f in bad]
                    mask=sum(1<<j for j in range(8) if any(row[j] for row in pick))
                    assert (fmpq_mat(pick).rank() if pick else 0)==mask.bit_count()
                    rank_by[str((field,q,ir,delta,tuple(sorted(bad))))]=int(mask)
                    tables[2*ti+pos,subset]=max(int(tables[2*ti+pos,subset]),mask.bit_count())
                    supports.add(mask)
    return tables,rank_by,supports

def pack_table(supports):
    perms=[tuple(WEIGHTS.index(tuple(w[i]*s for i,s in zip(perm,sg))) for w in WEIGHTS)
           for perm in permutations(range(3)) for sg in WEIGHTS]
    @cache
    def orbit(m):
        return tuple(sorted({sum(1<<p[j] for j in range(8) if (m>>j)&1) for p in perms}))
    canon={m:min(orbit(m)) for m in supports}
    @cache
    def fit(items,used=0):
        if not items:return True
        return any(not used&m and fit(items[1:],used|m) for m in orbit(items[0]))
    @cache
    def safe(ranks):
        # Every actual irreducible has codimension *at most* its tabulated
        # maximum. Include all witnessed lower-dimensional row spaces.
        choices=[sorted({canon[m] for m in supports if m.bit_count()<=r}) for r in ranks]
        return all(fit(tuple(sorted((x for x in v if x),key=int.bit_count,reverse=True))) for v in product(*choices))
    out=np.zeros(257,bool);good=[];excluded=[]
    def visit(part,rest,least):
        code=prod(PRIMES[k] for k in part)
        ok=safe(part)
        out[code]=ok
        (good if ok else excluded).append(part)
        for k in range(least,rest+1):visit(part+(k,),rest-k,k)
    visit((),8,1)
    return out,good,excluded

def threshold(costs,indices,class_ids,dims,pack):
    pvals=np.array(PRIMES,np.int64)
    result=np.empty(len(indices),np.float64)
    for i in range(0,len(indices),24000):
        s=slice(i,i+24000)
        rhs=costs[indices[s]]
        cls=class_ids[s]
        n=len(rhs);rows=np.arange(n)
        fees=np.sort(np.concatenate([np.zeros((n,1)),rhs.reshape(n,16)],axis=1),axis=1)
        lo=np.zeros(n,int);hi=np.full(n,16,int)
        for _ in range(5):
            mid=(lo+hi)//2
            cap=fees[rows,mid,None]
            bad=(rhs[:,:,0]>cap).astype(np.uint8)+2*(rhs[:,:,1]>cap)
            ranks=dims[cls,bad]
            tot=ranks.sum(axis=1)
            codes=np.minimum(256,pvals[ranks].prod(axis=1))
            ok=(tot<=8)&pack[codes]
            hi=np.where(ok,mid,hi);lo=np.where(ok,lo,mid+1)
        assert np.array_equal(lo,hi)
        result[s]=fees[rows,lo]
    return result

def solve(values,sys0,classes,dim,pack,cut=70):
    n,ar,ir,hs,owner,k,_=sys0
    v=np.append(values,0.)
    rounds=[]
    for _ in range(cut):
        check_stop()
        bd=threshold(v,n,classes,dim,pack)
        best=np.full(k,np.inf);np.minimum.at(best,ir,bd[ar])
        slots=np.maximum.reduceat(best,hs)
        new=v.copy();np.minimum.at(new,owner,slots)
        cnt=int(np.count_nonzero(new<v));rounds.append(cnt)
        if not cnt:break
        v=new
    return v[:-1],rounds

def main():
    st=perf_counter();tic=process_time();m=BothMenus()
    vals,known=m.history();vals=m.conservative(vals,known)
    simple=read(COST/'ward-profile-closure.json')
    system,classes=build(m,True)
    dim,detail,supports=spectator_table(sorted(m.types))
    pack,good,bad=pack_table(supports)
    print('exact projections',len(detail),'admitted / rejected size lists',len(good),len(bad),bad,flush=True)
    new=np.array(simple['effective_prices']);rounds={}
    # Rank seven in these base rates duplicates rank six.
    for r in range(3,7):
        old=new[:,r-3].copy();v,h=solve(old,system,classes,dim,pack)
        assert np.all(v<=old)
        new[:,r-3]=v;rounds[r]=h
        print('rank',r,'rounds',h,'CPU',round(process_time()-tic,2),flush=True)
    assert np.array_equal(np.array(simple['effective_prices'])[:,3],np.array(simple['effective_prices'])[:,4])
    new[:,4]=new[:,3]
    from certify_nine_grade_menus import checked_menus
    prices=new.tolist();menus=checked_menus(m,prices);rows=[]
    for (w,r),(old,_) in m.family.items():
        v=m.evaluate(w,r,prices)[0]
        for z in menus:
            if w==z['w']:v=min(v,z['rates'][r-3])
        rows.append([w,r,old,v])
        if w in (2,4) and r<7:print(w,r,round(v),flush=True)
    info=dict(verified_local_masks=detail,phantom_rank_table=dim.tolist(),good_partitions=good,
              excluded_partitions=bad,rounds=rounds,rows=rows,effective_prices=prices,
              known_profiles=len(known),elapsed_s=perf_counter()-st,cpu_s=process_time()-tic)
    (COST/'coherent-ward-profiles.json').write_text(json.dumps(info,separators=(',',':'))+'\n',encoding='ascii')
if __name__=='__main__':main()
