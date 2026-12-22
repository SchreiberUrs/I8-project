"""The classical source on exact null backgrounds with a closed simple bivector df wedge dg."""
from itertools import product,combinations
from collections import defaultdict
from math import prod,factorial
import numpy as np
from neutral_sewn_factor import graphs,slots,determinant,unit,hc,sha256

def case(k,p):
    gg,weights=graphs()
    modes=list(product(range(len(k)),range(len(p))))
    h=[tuple(x+y for x,y in zip(k[i],p[j])) for i,j in modes];a=[p[j] for i,j in modes]
    t=np.array([[[determinant((x,y,u,v)) for v in h] for u in h] for x,y in zip(h,a)],dtype=np.int64)
    d=np.array([[determinant((x,y,u,v)) for u,v in zip(h,a)]for x,y in zip(h,a)],dtype=np.int64)
    residual=defaultdict(int)
    for i,j in combinations(range(len(modes)),2):
        (m,n),(v,w)=modes[i],modes[j];residual[tuple(sorted((m,v))),tuple(sorted((n,w)))]+=int(d[i,j])
    assert not any(residual.values())
    total=defaultdict(int)
    # Enumerate by first four and last four labels, limiting the working array independently of total arity.
    n=len(h);half=np.array(list(product(range(n),repeat=4)),np.int16)
    for u in half:
        c=np.column_stack((np.broadcast_to(u,(len(half),4)),half))
        dv=d[c[:,2],c[:,7]];m=np.flatnonzero(dv)
        if not len(m):continue
        c=c[m];dv=dv[m];z=np.zeros(len(c),dtype=np.int64)
        for g,w in zip(gg,weights):
            if not w:continue
            row=dv.copy()
            for j,s in enumerate(slots):row*=t[c[:,s],c[:,g[2*j]],c[:,g[2*j+1]]]
            z+=w*row
        for q,v in zip(c[z!=0],z[z!=0]):
            ks=tuple(np.bincount(q//len(p),minlength=len(k)));ps=tuple(np.bincount(q%len(p),minlength=len(p)))
            total[ks,ps]+=int(v)
    total={k:v for k,v in total.items() if v}
    print("modes",n,"nonzero scalar coefficients of 80P",len(total),"examples",list(total.items())[:5],flush=True)
    return total
if __name__=="__main__":
    case([unit(0),unit(1)],[unit(2),unit(3)])

