"""Independent chiral-Fourier calibration at shared weight (3,0,-3)."""
from itertools import product
import numpy as np
import B5_fourspan_extreme as E
from seven_gram_chiral_recoupling import chiral_basis,theta_read
P=E.P
def changed(V,perm,eps):
    z=np.zeros_like(V)
    for m0 in np.flatnonzero(np.any(V,axis=0)):
        m=int(m0);inds=[];s=1
        for j in range(12):
            if not m>>j&1:continue
            h,f=divmod(j,2);r=h%3;b=h//3
            if eps[r]<0:s*=(-1)**b;b^=1
            inds.append(2*(perm[r]+3*b)+f)
        s*=(-1)**sum(a>b for k,a in enumerate(inds) for b in inds[k+1:])
        z[:,sum(1<<i for i in inds)]=s*V[:,m]%P
    return z
def run():
    V,H=chiral_basis('hook')
    # Both label weights have zero GL3 central weight, hence their six-plane chiral product is SO2-fixed.
    a=changed(V,(0,1,2),(1,-1,-1));b=changed(V,(2,0,1),(-1,1,1))
    w=(3,0,-3);cols={}
    for n in (4,8,12,16,20):
        k=(n-4)//4
        for m in E.head((k+2,k+2,k,k),w):
            v=(theta_read(a,H,m,b)[0]+theta_read(b,H,m,a)[0])%P
            if v:cols[m]=v
        print('raw zonal',n,len(cols),flush=True)
    out=E.higher(cols)
    by=sorted({m.bit_count() for m in out})
    print('Bhi output',[(n,sum(m.bit_count()==n for m in out)) for n in by],list(out.items())[:4],flush=True)
    for n in (6,10):
        x=E.higher({m:c for m,c in cols.items() if m.bit_count()==n-2})
        y=E.higher({m:c for m,c in cols.items() if m.bit_count()==n+2})
        keys=[m for m in set(x)|set(y) if m.bit_count()==n]
        if keys:
            z=next((m for m in keys if y.get(m)),None)
            if z is not None:
                d=-x.get(z,0)*pow(y[z],-1,P)%P
                print('ratio',n,d,all((x.get(m,0)+d*y.get(m,0))%P==0 for m in keys),flush=True)
if __name__=='__main__':run()
