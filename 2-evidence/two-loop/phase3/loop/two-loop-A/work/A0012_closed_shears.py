"""First necessary and sufficient singleton condition for a decomposable
null shear preserving physical rigid-Q closure with transported polarizations."""
from A0012_charged_volume import *
from A0012_nine_plane import qmatrix,rational
from collections import Counter
from time import perf_counter
def nbase(h):
    i=next(j for j,u in enumerate(h) if u)
    n=scale(Q(1,h[i]),unit(5,i))
    return n,[add(unit(5,j),scale(-h[j],n)) for j in range(5) if j!=i]
def null(rows,ncols):
    if not rows:return [list(unit(ncols,i)) for i in range(ncols)]
    red,q=qmatrix(rows).rref();piv=[];free=[]
    for j in range(ncols):
        if len(piv)<q and red[len(piv),j]:piv.append(j)
        else:free.append(j)
    out=[]
    for j in free:
        z=list(unit(ncols,j))
        for i,p in enumerate(piv):z[p]=-rational(red[i,j])
        out.append(z)
    return out
def K(h,st):
    n,vs=nbase(h);col=[]
    for v in vs:
        spin={((1<<i)|(1<<j)):n[i]*v[j]-n[j]*v[i] for i,j in combinations(range(5),2) if n[i]*v[j]!=n[j]*v[i]}
        col.append(fields(canonical(h,G['charge'](sparse(h),spin,st))))
    rows=[[c.get(r,0) for c in col] for r in sorted(set().union(*col))]
    return tuple(add(*(scale(c,v) for c,v in zip(x,vs))) for x in null(rows,4))
def run():
    h,vel,_=hdata();fs,w=vp.load_public();j=next(i for i,v in enumerate(w) if v);data={}
    for u in (0,1):
        H=[add(a,scale(u,b)) for a,b in zip(h,vel)]
        mats={}
        for i in range(8):
            pol=tuple(fs[j][2][i])+(0,);mats['neutral'+str(i)]=K(H[i],form(H[i],pol))
        for o in range(2):
            for a in range(4):
                top=states(H,o,a)[1]
                for i,v in top.items():mats[f'charged{o}-{a}-{i}']=K(H[i],v)
        data[u]={k:[[str(c) for c in v] for v in rows] for k,rows in mats.items()}
    return dict(kernels=data,polarization_row=j)
if __name__=='__main__':print(json.dumps(run(),indent=2))

