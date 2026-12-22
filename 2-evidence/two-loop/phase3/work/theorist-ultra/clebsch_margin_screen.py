"""Search occupancy classes in increasing number of constituent eight-neutral readings."""
from clebsch_fourier_margin import *
from clebsch_upper_projection import pivots
from neutral_merged_symbol import hc
import json
def main():
    st=monotonic();p=1009;ns=int(sys.argv[1]) if len(sys.argv)>1 else 252
    pr=Projection(p);fc=Factors(3,3);V=fc.values(frames(ns,3,3));star=np.array([pf(x,p) for x in gz("local-data")["particular"]],np.int64)
    parts=[(6,1,1),(5,2,1),(4,3,1),(4,2,2),(3,3,2)];jobs=sorted((len(tables(m,n)),m,n) for i,m in enumerate(parts) for n in parts[i:])
    done=[];data=[];basis=[]
    for cost,m,n in jobs:
        if cost>int(sys.argv[2]):break
        keys,mat=margin(m,n,fc);A=evaluate(keys,mat,V,p);b,u=pr.project(A);y=A@star%p;B=np.column_stack((b,u))
        rr=[cov.rank(z,p) for z in (A,A@pr.K,b,B,np.column_stack((B,y)))]
        print(cost,m,n,"features",len(keys),"ranks",rr,"elapsed",round(monotonic()-st,1),flush=True)
        done.append((m,n));data.append(A)
        basis.append(A[pivots(A.T,p)[0]]);sall=np.vstack(basis);bb,uu=pr.project(sall);U=np.column_stack((bb,uu));ss=sall@star%p
        ur=cov.rank(U.T,p);uy=cov.rank(np.column_stack((U,ss)).T,p)
        print('cumulative upper and with source',ur,uy,flush=True)
        if uy>ur:
            if '--save' in sys.argv:np.savez_compressed(hc.HERE/'clebsch-separating-fourier-margins.npz',margins=np.array(done),local=np.stack(data))
            break
        if rr[-1]>rr[-2]:
            print("single separating margin",flush=True)
            if "--save" in sys.argv:np.savez_compressed(hc.HERE/'clebsch-winning-margin.npz',m=m,n=n,keys=keys,coefficients=mat)
            break
    # Independent rows of each local class suffice for a union test.
    small=np.vstack([v[pivots(v.T,p)[0]] for v in data]);b,u=pr.project(small);y=small@star%p;B=np.column_stack((b,u))
    print("union reduced ranks",cov.rank(B.T,p),cov.rank(np.column_stack((B,y)).T,p),flush=True)
if __name__=="__main__":main()

