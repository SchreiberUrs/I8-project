"""Exact test for a sextic germ and its first two radial derivatives with vanishing lower data."""
from B9_compact_gradient import *
from verify_six_wave_lift import exact_kernel

def rows_at(X,g,d,a,z,order):
    ks,A=matrix(X,g,d,a,0,Q(z))
    keys=sorted(set(ks).union(*(set(c['radius']) for c in X)))
    base=dict(zip(ks,A));rows=[]
    for i in range(order):
        for k in keys:
            v=base.get(k,[0]*4)+[d*c['radius'].get(k,0) for c in X]
            rows.append({4*i+j:q for j,q in enumerate(v) if q})
    return rows

def main():
    for s,X in basics().items():
        for g in (2,3):
            for d in (1,-1):
                for a in (1,-1):
                    for z in map(Q,(1,2)):
                        vals=[]
                        for m in (1,2):
                            K=exact_kernel(rows_at(X,g,d,a,z,m),4*(m+1))
                            vals.append([{i:str(v) for i,v in u.items()} for u in K])
                        print(s,g,d,a,z,vals,flush=True)

if __name__=='__main__':main()
