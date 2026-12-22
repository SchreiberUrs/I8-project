"""Exact finite-field screen of two scalar f modes and three scalar g modes on a Killing neutral background."""
from clebsch_jet_probe import *
from clebsch_upper_projection import Projection,cov,pivots
from neutral_pair_space import unit
def jetset(n,first,nf,ng,p):
    modes=[[],[]];amps=[[],[]]
    for i in range(first,first+n):
        rng=np.random.default_rng(119353+159*i)
        vv=np.vstack((np.eye(4,dtype=np.int64),rng.integers(-3,4,(nf+ng-4,4))))
        # First two basis waves always go to f, the other two to g.
        split=[list(range(2))+list(range(4,4+nf-2)),[2,3]+list(range(4+nf-2,nf+ng))]
        for j in range(2):
            modes[j].append(vv[split[j]]);amps[j].append(rng.integers(1,8,len(split[j])))
    result=[]
    for mm,aa in zip(modes,amps):
        x=np.array(mm);a=np.array(aa);powers={():np.ones(x.shape[:2],np.int64)}
        y={}
        for d in range(1,8):
            for I in inds(d):
                powers[I]=powers[I[:-1]]*x[:,:,I[-1]]%p
                y[I]=(powers[I]*a).sum(axis=-1)%p
        result.append(y)
    return result

def batch(n,nf,ng,p):
    A=[];S=[]
    for j in range(0,n,16):
        a,s=calc(jetset(min(16,n-j),j,nf,ng,p),p);A.append(a);S.extend(s)
    A=np.vstack(A);S=np.array(S)
    pr=Projection(p);b,u=pr.project(A);reg=np.column_stack((b,u))
    print("frequency counts",nf,ng,"rank on whole, homogeneous, relative, all, with source", [cov.rank(t,p) for t in (A,A@pr.K,b,reg,np.column_stack((reg,S)))],flush=True)
    return A,S
if __name__=="__main__":batch(*(map(int,sys.argv[1:5])))

