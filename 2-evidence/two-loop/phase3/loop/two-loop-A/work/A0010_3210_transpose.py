"""Exact integer ordinary source row in the four local SU4 Fock species.
The common denominator is 840. The explicit top-splice component comes
from h=8, where the low homotopy has a Koszul norm remainder.
"""
from A0010_3210_row import *
import numpy as np
from A0006_benchmark import controls
from collections import Counter
H=np.array([0]+[int(840*weight(h)) for h in range(1,9)],dtype=np.int64)
@cache
def specs(single,f):
    out=[]
    for occ,nn,sg in expansions(single,0):
        # Chiral flavour-major -> raw flavour-major for n=7. Product of
        # the two block-permutation signs and the calibrated local sign.
        cw=[v.bit_count()%2 for v in occ]
        sg*=(-1)**sum((3+i+f)*q for i,q in enumerate(cw))
        raw=sum((1,0,3,2)[v]<<(2*j) for j,v in enumerate(occ))
        out.append((raw,sg,*nn))
    return np.array(out,dtype=np.int64).T
def row():
    src=cseed();packages=[[] for i in range(5)]
    for seed,coef in src.items():
        c=sign_flav(seed,None);orient=(-1)**sum(c[f][j]*c[g][k] for j in range(3) for k in range(j+1,3) for f in range(4) for g in range(f))
        coef*=orient
        d0=[8-((seed>>(8*j))&255).bit_count() for j in range(3)]
        pack=0;sg=coef;ns=[0,0,0]
        for f in range(4):
            single=sum(((seed>>(8*j+2*f))&3)<<(2*j) for j in range(3))
            a=specs(single,f);sh=[1]*4;sh[f]=len(a.T)
            arr=[x.reshape(sh) for x in a]
            pack=pack+(arr[0]<<(8*f));sg=sg*arr[1]
            ns=[x+y for x,y in zip(ns,arr[2:])]
        h=sum(ns);ds=[a+b for a,b in zip(d0,ns)]
        def take(j,q,k):
            if np.any(q):packages[j].append((pack[q],np.broadcast_to(k,pack.shape)[q]))
        take(0,h==0,sg*840)
        for j in range(3):
            q=(ds[j]==limits[j]+1)&(ns[j]>0)
            for i in range(3):
                if i!=j:q=q&(ds[i]<=limits[i])
            take(j+1,q,-sg*H[h]*ns[j])
        q=(h==8)
        for i in range(3):q=q&(ds[i]==limits[i])
        take(4,q,-sg*840)
    rows=[]
    for packs in packages:
        k=np.concatenate([a for a,b in packs]);v=np.concatenate([b for a,b in packs]);idx=np.argsort(k)
        k=k[idx];v=v[idx];keys,ix=np.unique(k,return_index=True);vs=np.add.reduceat(v,ix)
        rows.append({int(a):int(b) for a,b in zip(keys,vs) if b})
    return rows
def unpack(k):return tuple(int(k>>(8*i))&255 for i in range(4))
def combine(t):return sum(x<<(8*i) for i,x in enumerate(t))
def main():
    controls();r=row()
    return dict(denominator=840,coordinates=['low graviton','high k3 spinor','high k2 spinor','high k1 spinor','eight-low splice'],
                support=[len(z) for z in r],l2_norms=[sum(v*v for v in z.values()) for z in r],
                raw_sector_profiles=[dict(Counter(str(tuple(sorted(x.bit_count() for x in unpack(k)))) for k in z)) for z in r])
if __name__=='__main__':print(json.dumps(main(),indent=2))
