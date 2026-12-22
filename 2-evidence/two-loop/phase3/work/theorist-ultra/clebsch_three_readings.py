"""Three Fourier readings with the released charged momenta and zero neutral descendant on every kernel."""
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations,permutations,product
from math import factorial,prod
from collections import Counter
import json,sys
import numpy as np
import neutral_sewn_factor as src
import neutral_merged_symbol as merged
from neutral_pair_space import unit,determinant,hc

def background():
    ks=[unit(0),unit(1)];ps=[unit(2),unit(3)]
    return [tuple(x+y for x,y in zip(k,p)) for k,p in product(ks,ps)],[p for k,p in product(ks,ps)]
def counts(m,n,total=8):
    return [(j,m-j,n-j,total-m-n+j) for j in range(max(0,m+n-total),min(m,n)+1)]
def signed_modes(ct):
    return [i for i,n in enumerate(ct) for _ in range(n)]
def public_read(ct,h,a):
    l=signed_modes(ct);hs=[h[i] for i in l];av=[a[i] for i in l]
    gg,w=src.graphs();g,con=src.split(gg,w,hs,av,src.coefficients(hs))
    return Q(sum(con),80)
def rows4():
    h,a=background();G=merged.graphs();N=len(G);p=np.array(list(product(range(4),repeat=6)),dtype=np.int64)
    # Slot 6 holds one of the two constituent momenta or their common sum.
    q=tuple(x+y for x,y in zip(h[0],h[3]));hs=h+[q]
    t=np.array([[[determinant((x,y,u,v)) for v in hs] for u in hs] for x,y in zip(h,a)],dtype=np.int64)
    tab=np.zeros((9,9,N),np.int64); merged_check=np.zeros_like(tab)
    for w,scale,mode in [(0,1,'endpoint'),(3,1,'endpoint'),(1,-1,'endpoint'),(2,-1,'endpoint'),(4,1,'merged'),(4,-1,'merged')]:
        perm=np.column_stack((p,np.full(len(p),w)));target=merged_check if mode=='merged' else tab
        for k in range(0,N,50):
            gs=G[k:k+50];v=np.ones((len(p),len(gs)),np.int64)
            for i in range(6):v*=t[p[:,i,None],perm[:,gs[:,i,0]],perm[:,gs[:,i,1]]]
            # Removing either opposite pair leaves one of each f and g label removed.
            m=(p<2).sum(axis=1)+1;n=(p%2==0).sum(axis=1)+1
            np.add.at(target[:,:,k:k+len(gs)],(m,n),scale*v)
    assert not np.any(merged_check)
    return tab

def main():
    for path,v in hc.PINS.items():assert sha256(path.read_bytes()).hexdigest()==v
    field,a=background();m,n=5,6
    candidates=counts(m,n);spec=[];neutral=Counter()
    for ct in candidates:
        l=signed_modes(ct);norm=Q(1,prod(factorial(z) for z in ct))
        y=public_read(ct,field,a)
        for i,j in combinations(range(8),2):
            u,v=l[i],l[j];d=determinant((field[u],a[u],field[v],a[v]))
            if not d:continue
            s=tuple(sorted(l[k] for k in range(8) if k not in (i,j)))
            q=tuple(x+y for x,y in zip(field[u],field[v]))
            neutral[q,s]+=norm*d
        spec.append(dict(counts=ct,coefficient=str(norm),P=str(y),weighted_P=str(y*norm)))
    assert all(x==0 for x in neutral.values())
    total=sum(Q(r['weighted_P']) for r in spec);assert total==Q(9,10)
    # A determinant-one shear maps the total to the public A12 center, keeping its charged pair exactly.
    old=(m,8-m,n,8-n);goal=tuple(-x for x in hc.geom()[9][:4]);dw=tuple(x-y for x,y in zip(goal,old))
    # Find a rational functional taking 1 on old and zero on dw. This preserves the four-volume.
    for i,j in combinations(range(4),2):
        det0=old[i]*dw[j]-old[j]*dw[i]
        if det0:break
    def transform(z,i=i,j=j):return tuple(Q(x)+Q(z[i]*dw[j]-z[j]*dw[i],det0)*y for x,y in zip(z,dw))
    assert transform(old)==goal and determinant(tuple(transform(unit(k)) for k in range(4)))==1
    tab=rows4();loc=merged.gz("local-data");star=list(map(Q,loc["particular"]))
    assert sum(b*int(v) for b,v in zip(star,tab[m,n]))==total
    from neutral_clebsch_source import case
    z=case([unit(0),unit(1)],[unit(2),unit(3)])
    for i in range(9):
        for j in range(9):
            pp=Q(z.get(((i,8-i),(j,8-j)),0),80)
            assert sum(b*int(v) for b,v in zip(star,tab[i,j]))==pp
    print("spectrum readings",spec,"P",total,flush=True)
    print("zero raw returns",dict(neutral),"first ten binaries",tab[m,n,:10].tolist(),flush=True)
    print("ranks all margins",[(p,merged.cov.rank(tab.reshape(81,-1),p)) for p in (1009,1013)],flush=True)
    record=dict(margins=(m,n),modes=field,polarizations=a,readings=spec,P=str(total),
                old_total=old,new_total=goal,shear=[list(map(str,transform(unit(k)))) for k in range(4)],
                response_count=787,binary=list(map(int,tab[m,n])),neutral_spectators=[list(x[1]) for x in neutral])
    if "--save" in sys.argv:
        (hc.HERE/"clebsch-three-readings.json").write_text(json.dumps(record,indent=2)+"\n",encoding="ascii")
        np.savez_compressed(hc.HERE/"clebsch-four-mode-symbol.npz",binary=tab)
if __name__=="__main__":main()

