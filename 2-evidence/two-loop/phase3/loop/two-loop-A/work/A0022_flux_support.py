"""Universal joint Cartan support of every hard-form singleton Hessian, over all four hard momentum and eleven routing coordinates."""
from collections import Counter
from itertools import product
from time import perf_counter
import json
import numpy as np
from A0022_flux_space import *
from A0012_physical_kernels import C3
from A0013_angular_transfer import controls
def component_weights():
    ax=[(4,9),(2,7),(3,8)]
    v=[tuple(2*(int(i==e)-int(i==f)) for e,f in ax) for i in range(11)]
    s=[tuple(1-2*((m>>e)&1) for e,f in ax) for m in range(32)]
    def add(*vs):return tuple(map(sum,zip(*vs)))
    return dict(H=[add(v[i],v[j]) for i,j in HIDX],C=[add(*(v[i] for i in z)) for z in C3],
        S=[add(vv,ww) for vv in v for ww in s],w=s)
def main():
    controls();st=perf_counter();r=component_weights();I=np.eye(11,dtype=np.int64);gam=free()[1]
    B=np.asarray([[int(__import__('A0012_physical_kernels').G['bil']({a:1},{b:1})) for b in range(32)] for a in range(32)])
    pairs=set();entries=Counter();ncheck=0
    def record(s,sp,x):
        nonlocal ncheck
        i,j=np.nonzero(x);ncheck+=len(i)
        for a,b in set(zip(i.tolist(),j.tolist())):pairs.add((s,sp[0],sp[1],r[sp[0]][a],r[sp[1]][b]))
    for sign0,axes in ((1,(2,3,4)),(-1,(7,8,9))):
        for p in (I[0],I[1],I[5],I[6]):
            controls();F=basis_form(p,axes);ff=array(F);R=maxsource(ff);P=spin(ff);record(sign0,'SS',P)
            sl=dirac(p,gam)
            for a in axes:sl=sl@gam[a].toarray()
            record(sign0,'ww',B@sl)
            for k in I:
                C=cs(F,k);M=R@dC(k).toarray();record(sign0,'CC',C);record(sign0,'HC',M);record(sign0,'CH',M.T)
    out={};diagnostics=[]
    for d in (1,2,3):
        pset=sorted(set((sg,a,b,qa[:d],qb[:d]) for sg,a,b,qa,qb in pairs))
        for sg,a,b,x,y in pset:
            dev=[2*sg+i+j for i,j in zip(x,y)]
            assert sum(map(abs,dev))<=(2 if a+b in ('CC','HC','CH') else 0),(sg,a,b,x,y)
            if a==b=='C':assert all(i*sg<=0 and j*sg<=0 for i,j in zip(x,y))
        for sp in ('CC','HC','CH','SS','ww'):
            pa=[(x,y) for sg,a,b,x,y in pset if sg==1 and a+b==sp]
            ws=[sorted({v[:d] for v in r[s]}) for s in sp];z=2 if sp in ('CC','HC','CH') else 0
            old=sum(sum(abs(u+v+2) for u,v in zip(x,y))<=z for x in ws[0] for y in ws[1])
            diagnostics.append([d,sp,len(pa),old])
        out[str(d)]=[[sg,a,b,x,y] for sg,a,b,x,y in pset]
    print(json.dumps(dict(marginal_support=out,counts_by_projection=diagnostics,full_tensor_entries_scanned=ncheck,
       scope='Exact coefficientwise support in four independent hard-momentum components and eleven entering-momentum coordinates. Row/column weights are those of the two incoming external tensor slots prior to the propagator.',seconds=perf_counter()-st),indent=2))
if __name__=='__main__':main()

