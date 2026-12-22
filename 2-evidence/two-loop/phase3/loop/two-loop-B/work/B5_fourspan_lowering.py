"""Weight by weight construction of the Sp6 label tensor and the four-span spin map."""
from functools import cache
from itertools import combinations
import numpy as np
import B5_fourspan_extreme as E
P=E.P
simple=((1,-1,0),(0,1,-1),(0,0,2))
roots=(((1,0,1),(3,4,-1)),((2,1,1),(4,5,-1)),((5,2,1),))
def coeff(v,i):return v.get(i,0)
def lower_t(v,i):
    out={}
    for key,c in v.items():
        for k,mask in enumerate(key):
            for a,b,s in roots[i]:
                z=E.move(mask,a,b)
                if z:E.add(out,key[:k]+(z[0],)+key[k+1:],s*c*z[1])
    return out
def lower_f(v,i):
    out={}
    for m,c in v.items():
        for a,b,s in roots[i]:
            for f in range(4):
                z=E.move(m,4*a+f,4*b+f)
                if z:E.add(out,z[0],s*c*z[1])
    return out
def valid(nu,wt):
    ab=sorted(map(abs,wt),reverse=True)
    return all(sum(ab[:i+1])<=sum(nu[:i+1]) for i in range(3)) and sum(nu)%2==sum(wt)%2
def pivot(v,bs):
    w=v.copy()
    while w:
        k=min(w);c=w[k]
        if k not in bs:
            bs[k]={j:x*pow(c,-1,P)%P for j,x in w.items()};return True
        for j,x in bs[k].items():E.add(w,j,-c*x)
    return False
@cache
def module(nu,wt):
    if not valid(nu,wt):return []
    if wt==nu:
        key=tuple((1<<sum(i>j for i in nu))-1 for j in range(nu[0]))
        return [((),{key:1})]
    bs={};out=[]
    for i,rt in enumerate(simple):
        parent=tuple(x+y for x,y in zip(wt,rt))
        for word,v in module(nu,parent):
            w=lower_t(v,i)
            if pivot(w,bs):out.append((word+(i,),w))
    return out
def heights(nu,wt):
    bs=module(nu,wt);cols=[];fock=E.fibre(nu)
    for v in fock:
        @cache
        def word(w):
            return lower_f(word(w[:-1]),w[-1]) if w else v
        cols.append([E.higher(word(w)) for w,_ in bs])
        word.cache_clear()
    return bs,cols
def coeff_matrix(nu,wt,low=False):
    bs,cols=heights(nu,wt)
    if not bs:return [],[],np.zeros((0,0),dtype=np.int64)
    mats=[col for b in cols for col in b]
    masks=sorted({m for col in mats for m in col if not low or m.bit_count()<12})
    arr=np.array([[col.get(m,0) for col in mats] for m in masks],dtype=np.int64).reshape(len(masks),len(mats))
    g=np.array([[sum(x*h.get(k,0) for k,x in v.items())%P for _,h in bs] for _,v in bs],dtype=np.int64)
    from geometric_trace_map import rr
    a,ci,_=rr(np.column_stack((g,np.eye(len(g),dtype=np.int64))),P)
    assert ci[:len(g)]==list(range(len(g))),('Gram',nu,wt)
    gi=a[:,len(g):]
    if len(masks):arr=np.column_stack([arr[:,i:i+len(g)]@gi%P for i in range(0,arr.shape[1],len(g))])
    return [v for _,v in bs],masks,arr
def estimate():
    from geometric_trace_map import rr
    from itertools import combinations_with_replacement
    nus=[(0,0,0),(1,1,0),(2,2,0),(3,1,0),(4,0,0),(3,3,0),(3,2,1),(4,1,1),(4,2,2),(4,4,0)]
    for wt in [(0,0,0),(1,0,-1),(2,0,-2),(2,-1,-1),(2,1,1),(2,2,0),(3,0,-3),(3,1,0),(2,2,-4),(4,0,0)]:
        base={};msg=[]
        for nu in nus:
            bs,m,arr=coeff_matrix(nu,wt)
            old=len(base)
            for row in arr.T:
                pivot({m[i]:int(row[i]) for i in np.flatnonzero(row)},base)
            msg.append((len(bs),len(base)-old))
        print(wt,msg,flush=True)
if __name__=='__main__':estimate()
