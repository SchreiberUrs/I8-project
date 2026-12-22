"""Minimax physical dictionaries from the homogeneous *classical* Ward equations.
At a generic rank-three site an independent two-spinor coefficient can erase
one chosen spectator of the diagonal charge while retaining the target leg.
"""
from array import array
from collections import Counter,defaultdict
from functools import cache
from hashlib import sha256
from time import process_time,perf_counter
import json,sys
from price_root_profiles import A,COST,ULTRA,check_stop,read
sys.path[:0]=[str(A),str(ULTRA)]
import physical_gravitino_cut
import numpy as np
from ward_physical_fock import physical_blocks,leg_masks
from refine_portfolio import BothMenus

def local_images(prime):
    by=defaultdict(list);tags={};receipt={}
    for d in range(9):
        blocks,_=physical_blocks(d,prime)
        for ir,field,b in blocks:
            tags.setdefault((field,4-d),[]).append(ir)
        for dq in (-1,1):
            e=d-dq
            if not 0<=e<=8:continue
            target,inv=physical_blocks(e,prime);indices={m:i for i,m in enumerate(leg_masks(e))}
            for field in sorted({x[1] for x in blocks}):
                source=np.column_stack([b for _,f,b in blocks if f==field])
                hits=set();src=(field,4-d)
                for j in range(8):
                    op=np.zeros((len(indices),len(source)),dtype=np.int64)
                    for i,m in enumerate(leg_masks(d)):
                        if bool(m&(1<<j))!=(dq==1):continue
                        op[indices[m^(1<<j)],i]=(-1)**((m&((1<<j)-1)).bit_count())
                    value=inv@(op@source)%prime
                    start=0
                    for ir,f,b in target:
                        if np.any(value[start:start+b.shape[1]]):hits.add((f,4-e,ir))
                        start+=b.shape[1]
                for f,q,ir in hits:by[f,q,ir].append(src)
                receipt[str((field,4-d,dq))]=sorted(hits)
    return by,tags,receipt

def build(m, extended=False, metadata=False):
    types=sorted(m.types);at={t:i for i,t in enumerate(types)}
    codes={t:1<<(4*i) for t,i in at.items()}
    profiles=[tuple(sorted(zip(s,q))) for s,q in zip(m.word,m.q)]
    key={sum(codes[t] for t in profile):i for i,profile in enumerate(profiles)}
    bycharge={q:[s for s in types if s[1]==q] for q in range(-4,5)}
    images,tags,rec=local_images(65521)
    by2,_,_=local_images(1009)
    assert all(set(v)==set(by2[k]) for k,v in images.items())
    empty=len(profiles)
    # Each candidate centre source has eight spectator slots, each of which
    # has at most two possible physical species after a charge action.
    centres=[];classes=array('B');neigh=array('i');arc_candidates=array('i');arc_ir=array('i');slot_starts=[];slot_owner=[];ircount=0
    for i,profile in enumerate(profiles):
        if i%512==0:check_stop()
        base=sum(codes[t] for t in profile)
        for target in sorted(set(profile)):
            rest=list(profile);rest.remove(target)
            slot_starts.append(ircount);slot_owner.append(i)
            names=tags[target]
            sources=set(s for ir in names for s in images[*target,ir])
            for source in sorted(sources):
                delta=target[1]-source[1]
                assert abs(delta)==1
                inp=base-codes[target]+codes[source]
                if metadata:centres.append((len(slot_starts)-1,at[target],at[source]))
                if extended:classes.extend(2*at[t]+int(delta==1) for t in rest)
                neighbors=[]
                for other in rest:
                    got=[key[inp-codes[other]+codes[t]] for t in bycharge.get(other[1]+delta,())]
                    neighbors.append((got+[empty,empty])[:2])
                idx=len(neigh)//16;neigh.extend(x for pair in neighbors for x in pair)
                for j,ir in enumerate(names):
                    if source in images[*target,ir]:
                        arc_candidates.append(idx);arc_ir.append(ircount+j)
            ircount+=len(names)
    system=(np.frombuffer(neigh,dtype=np.int32).reshape(-1,8,2),np.array(arc_candidates,dtype=np.int32),
            np.array(arc_ir,dtype=np.int32),np.array(slot_starts,dtype=np.int32),
            np.array(slot_owner,dtype=np.int32),ircount,rec)

    if metadata:
        assert extended
        return system,np.frombuffer(classes,dtype=np.uint8).reshape(-1,8),np.asarray(centres,dtype=np.int32)
    return (system,np.frombuffer(classes,dtype=np.uint8).reshape(-1,8)) if extended else system

def optimize(values,system,erase=True):
    n,arc,br,heads,owners,ic,_=system
    v=np.append(np.array(values,dtype=float),0.)
    history=[]
    for it in range(75):
        check_stop()
        both=np.maximum(v[n[:,:,0]],v[n[:,:,1]])
        # One chosen spectator may be killed by choosing the global
        # two-spinor coefficient. This applies separately for each source.
        bound=(np.partition(both,-2,axis=1)[:,-2] if erase else both.max(axis=1))
        irs=np.full(ic,np.inf)
        np.minimum.at(irs,br,bound[arc])
        slots=np.maximum.reduceat(irs,heads)
        new=v.copy()
        np.minimum.at(new,owners,slots)
        ch=int(np.count_nonzero(new<v));history.append(ch)
        if not ch:break
        v=new
    else:raise RuntimeError('fixed point not reached')
    return v[:-1],history

def main():
    st=perf_counter();tic=process_time();m=BothMenus()
    vals,known=m.history();vals=m.conservative(vals,known)
    check_stop();sys0=build(m);print('built',len(sys0[0]),sys0[-2],round(perf_counter()-st,1),flush=True)
    wins=[];controls=[];methods={};vs=np.array(vals)
    for r in range(3,8):
        v0,h0=optimize(vs[:,r-3],sys0,False)
        v,h=optimize(v0,sys0)
        assert np.all(v<=v0) and np.all(v0<=vs[:,r-3])
        wins.append(v);controls.append(v0);methods[r]=[h0,h]
    new=np.column_stack(wins).tolist()
    from certify_nine_grade_menus import checked_menus
    menus=checked_menus(m,new)
    rows=[]
    for (w,r),(old,_) in m.family.items():
        op=m.evaluate(w,r,vals)[0]
        s=m.evaluate(w,r,new)[0]
        for z in menus:
            if z['w']==w:s=min(s,z['rates'][r-3])
        rows.append([w,r,old,op,s])
        if r<=6:print(w,r,round(op),round(s),round(op/s,5),flush=True)
    outfile=COST/'ward-profile-closure.json'
    out=dict(arc_candidates=len(sys0[0]),slot_irreps=sys0[-2],local_images=sys0[-1],rows=rows,
             rounds=methods,known_profiles=len(known),effective_prices=new,
             runtime_s=perf_counter()-st,cpu_s=process_time()-tic,
             price_input=sha256((ULTRA/'simplex-global-profile-price-02468.json').read_bytes()).hexdigest())
    outfile.write_text(json.dumps(out,separators=(',',':'))+'\n',encoding='ascii')
if __name__=='__main__':main()
