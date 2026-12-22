"""Reprice upper products using certified two-leaf tensors and species-dependent real poles."""
from collections import Counter
from functools import cache
from time import process_time,perf_counter
import json
from joint_upper_currents import (COST, ULTRA, Q, H, C, read, check_stop, singleton_maps,
                                 parent_map, tariffs, choices, collapse, plus, table, pencil)

def branch_profile(ref, exact_two, chain):
    @cache
    def profile(labels, field):
        if not labels:
            return {} if field==C else None
        if len(labels)==1 and not (ref[labels[0]] & field):
            return None
        if len(labels)==2 and not (exact_two[labels] & field):
            return None
        possibilities=[]
        for i,k in enumerate(labels):
            if i and labels[i-1]==k:
                continue
            predecessor=labels[:i]+labels[i+1:]
            for prior in ((C,) if field==H else (H,C)):
                branch=profile(predecessor,prior)
                if branch is not None:
                    possibilities.append(branch)
            if field==H:
                for j in range(i+1,len(labels)):
                    sub=labels[:i]+labels[i+1:j]+labels[j+1:]
                    branch=profile(sub,H)
                    if branch is not None:
                        possibilities.append(branch)
        if not possibilities:
            return None
        subtotal=[0]*6
        for lab in labels:
            subtotal[lab//2]+=1
        # Use the exact common mass in the historical geometry, including repeated slopes.
        root=chain(tuple(subtotal))
        envelope={}
        for branch in possibilities:
            for pole,order in branch.items():
                envelope[pole]=max(envelope.get(pole,0),order)
        envelope[root]=envelope.get(root,0)+1
        return envelope
    return profile

def main():
    tic=process_time();st=perf_counter()
    centers=read(ULTRA/'rank-three-axis-centers.json')['centers']
    rule=read(ULTRA/'five-three-ordinary-exact.json')
    hard=read(ULTRA/'rank-three-angular-rule.json')['hard_pairs']
    base=read(COST/'joint-upper-currents.json')
    tags=singleton_maps(centers,hard)
    pairdata=read(COST/'pair-upper-support.json')['pair_tags']
    pair={}
    for k,val in pairdata.items():
        ic,j,axis,leg,i,l=map(int,k.split(','))
        pair.setdefault((ic,j,axis,leg),{})[i,l]=val
    from five_three_pencil_price import RHO, dot
    def root_at(c):
        hs=[tuple(map(Q,row)) for row in c['centered_frequencies']]
        @cache
        def root(q):
            v=[sum(x*h[d] for x,h in zip(q,hs)) for d in range(4)]
            return -dot(RHO[0],v)/dot(RHO[1],v)
        return root
    roots=[root_at(c) for c in centers]
    full=[pencil(c) for c in centers]
    idx={tuple(c['color_pair']):i for i,c in enumerate(centers)}
    prior={k:parent_map(t) for k,t in tags.items()}
    profiles={k:branch_profile(t,pair[k],roots[k[0]]) for k,t in tags.items()}
    get=tariffs();savings=Counter();nodecounts=Counter();keepgross=Counter();previous=Counter();extra_common=Counter()
    def flat(xs):
        return tuple(i for i,c in enumerate(xs) for _ in range(c))
    def nodes(prof,K=10):
        d=sum(prof.values())
        return d+(1 if all(x==1 for x in prof.values()) else 2*K)
    for ix,(which,counts) in enumerate(rule['support']):
        if ix%8==0:
            check_stop()
        ic=idx[tuple(which)];row=table(counts);ch=full[ic]
        for x in choices(row,4):
            rest=tuple(a-b for a,b in zip(row,x));fx=flat(x);a=len(fx);px=ch(collapse(x))
            for y in choices(rest,2):
                fy=flat(y);b=len(fy);old_nodes=nodes(plus(px,ch(collapse(y))))
                m=tuple(sorted((u-v for u,v in zip(rest,y) if u>v),reverse=True))
                for s,t,fee,elidable in get(a,b,m):
                    for j in range(2):
                        for ax in range(2):
                            key=(ic,j,ax);kl=key+(0,);kr=key+(1,)
                            if not(prior[kl](fx)&s and prior[kr](fy)&t):
                                continue
                            l=profiles[kl](fx,s);r=profiles[kr](fy,t)
                            if l is None or r is None:
                                n1=n2=0
                            else:
                                p=plus(l,r)
                                n1=nodes(p)
                                # One singular vector per 3-form, two per metric, and at most
                                # one unpaired ambient volume. Derivative momenta are tangent.
                                n2=nodes(p,min(10,8-a-b+(2 if s==H else 1)+(2 if t==H else 1)+1))
                            assert 0<=n2<=n1<=old_nodes
                            previous[a+b]+=old_nodes*fee;keepgross[a+b]+=n1*fee
                            delta=old_nodes-n1
                            savings['no surviving branch' if n1==0 else 'smaller pole envelope']+=delta*elidable
                            savings['local arity pole cap']+=(n1-n2)*elidable
                            extra_common[a+b]+=delta*(fee-elidable)
                            nodecounts[str((a+b,old_nodes,n1,n2))]+=1
    previous=sum(previous.values());keepgross=sum(keepgross.values());extra_common=sum(extra_common.values())
    historical=base['revised']
    assert abs(previous-base['total_before_common_reservation'])<=1e-12*historical
    new=historical-savings['no surviving branch']-savings['smaller pole envelope']
    assert abs(new-keepgross-extra_common-base['common_reservation_retained'])<=1.e-12*historical
    allnew=new-savings['local arity pole cap']
    result=dict(previous=historical,new_graph_and_shared=new,with_arity_cap=allnew,
                saving_by_mechanism=savings, extra_common_retained=extra_common, replay_roundoff=previous-base['total_before_common_reservation'],
                nodes=nodecounts,cpu_s=process_time()-tic,elapsed_s=perf_counter()-st)
    (COST/'pair-upper-prices.json').write_text(json.dumps(result,indent=2)+'\n',encoding='ascii')
    print('prior, new, arity, savings, CPU',historical,new,allnew,dict(savings),result['cpu_s'],flush=True)

if __name__=='__main__':
    main()
