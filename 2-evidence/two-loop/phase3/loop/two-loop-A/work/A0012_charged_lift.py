"""Place the six positive hard stripping charges on the two charged trace slots."""
from A0012_top_waves import *
from A0012_cut_bridge import interior,sympair,sym,combine,sdot
from collections import Counter
import json
def center():
    h,_,_=hdata();return h
def states(h,ori,axis):
    legs=(8+ori,9-ori)
    T=basis(neg_matrix(h,legs),legs,15);assert T
    ret={}
    for i in legs:
        a=unit(5,axis);n=slot_n(h[i],h[i],h[i]);p=sparse(h[i])
        v=odd(h[i],add(a,scale(-Q(dot(a,h[i]),h[i][4]),unit(5,4)))) if i==legs[0] else form(h[i],a)
        for j,k in T['positive']:
            if j==i:v=G['charge'](p,{1<<k if k<5 else sum(1<<a for a in PAIRS[k-5]):1},v)
        if v[0]:v=(1,rs_gauge(h[i],n,v[1]))
        else:
            H,C=v[1];H={k:a for k,a in H.items() if k[0]<=k[1]}
            ns={j+5:a for j,a in enumerate(n) if a};t=sympair(ns,H)
            xi=combine((1,t),(-sdot(ns,t)/2,p))
            H=combine((1,H),(-2,sym(p,xi)))
            C=combine((1,C),(-1,G['formwed_vec'](p,interior(ns,C))))
            v=(0,(H,C))
        ret[i]=v
    return T,ret
def weights(v):
    def w(j):return 2 if j<5 else -2 if j<10 else 0
    if v[0]:return sorted({w(j)+5-2*int(k).bit_count() for j,k in v[1]})
    H,C=v[1]
    return dict(H=sorted({w(i)+w(j) for i,j in H}),C=sorted({sum(w(i) for i in range(11) if k>>i&1) for k in C}))
def main():
    h=center();rows=[]
    for i in (0,1):
        for a in range(4):
            T,r=states(h,i,a);rows.append(dict(orientation=i,axis=a,det=T['determinant'],ops=T['positive'],return_weights={j:weights(v) for j,v in r.items()}))
    print(json.dumps(rows,indent=2))
if __name__=='__main__':main()

