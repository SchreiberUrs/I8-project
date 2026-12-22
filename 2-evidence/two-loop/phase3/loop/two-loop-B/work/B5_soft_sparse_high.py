"""Sparse Gauss elimination for highest-vector equations, with a Weyl dimension check."""
from B5_soft_tate_weights import *
from time import monotonic
@cache
def highest(d,a):
    n=multiplicity(d,a);l=len(basis(d,a)[0])
    if n==0:return np.zeros((l,0),np.int64)
    rows=[]
    for k in range(3):
        group=[{} for _ in basis(d,add(a,roots[k]))[0]]
        rr,cc,vv=links(d,a,k)
        for r,c,v in zip(rr.tolist(),cc.tolist(),vv.tolist()):
            z=group[r];z[c]=(z.get(c,0)+v)%P
        rows.extend(group)
    rows.sort(key=len)
    piv={}
    for z in rows:
        while z:
            j=min(z);v=z[j]
            if not v:
                del z[j];continue
            if j not in piv:
                s=pow(v,-1,P);piv[j]={c:(b*s)%P for c,b in z.items() if b};break
            for c,b in piv[j].items():
                h=(z.get(c,0)-v*b)%P
                if h:z[c]=h
                else:z.pop(c,None)
    free=sorted(set(range(l))-set(piv))
    assert len(free)==n,(d,a,n,len(free))
    H=np.zeros((l,n),np.int64);H[free]=np.eye(n,dtype=np.int64)
    for j,row in sorted(piv.items(),reverse=True):
        keys=list(row);H[j]=(-np.array(list(row.values()),np.int64)@H[keys])%P
    return H
if __name__=='__main__':
    for d in configs(2):
        for a in [(2,2,2),(0,0,0)]:
            t=monotonic();v=highest(d,a);print(d,a,v.shape,round(monotonic()-t,2),flush=True)
