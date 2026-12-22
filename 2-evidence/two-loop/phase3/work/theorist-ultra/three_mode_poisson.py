"""Three scalar frequencies on either side, with a common shifted Fourier coefficient enforcing a nondegenerate Poisson equation."""
from clebsch_jet_probe import np,inds,hc,calc,cuts
from clebsch_upper_projection import Projection,pivots
from time import monotonic
import sys
P=1009
def tensors(n,first,integral=False):
    pars=np.stack([np.random.default_rng(37213+251*i).integers(1,5 if integral else P,5,dtype=np.int64) for i in range(first,first+n)])
    a,b,c,d,t=pars.T
    t1=np.zeros((n,3,4),dtype=np.int64);t2=t1.copy()
    t1[:,0,0]=1;t1[:,1,2]=1;t1[:,2,0]=1;t1[:,2,2]=a;t1[:,2,3]=b
    t2[:,0,1]=1;t2[:,1,3]=1;t2[:,2,1]=1;t2[:,2,2]=a;t2[:,2,3]=b
    def derivatives(v,z):
        W=np.column_stack((np.ones(n,np.int64),z,t))
        D={():W}
        for j in range(1,8):
            for I in inds(j):D[I]=D[I[:-1]]*v[:,:,I[-1]]%P
        return {I:q.sum(axis=1)%P for I,q in D.items() if I}
    return derivatives(t1,c),derivatives(t2,d),a,b
def run(n,save):
    A=[];Y=[];pr=Projection(P);start=monotonic()
    for i in range(0,n,12):
        f,g,a,b=tensors(min(12,n-i),i)
        if i==0:
            for j in range(7):
                for I in inds(j):
                    z=sum(m*((b if k==0 else a)*
                        (f[tuple(sorted(X+(k,)))]*g[tuple(sorted(Y+(k+2,)))]-f[tuple(sorted(X+(k+2,)))]*g[tuple(sorted(Y+(k,)))])) for X,Y,m in cuts(I) for k in (0,1))
                    assert not np.any(z%P)
        m,y=calc((f,g),P);A.append(m);Y.extend(y)
    A=np.vstack(A);b,u=pr.project(A);cols=pivots(np.column_stack((b,u,Y)),P)[0]
    print('three-mode common shift',n,'binary rank',len(pivots(A,P)[0]),'comparison rank',len(cols),'source separates',430 in cols,'point sources',np.count_nonzero(Y),'elapsed',round(monotonic()-start,1),flush=True)
    if save:np.savez_compressed(hc.HERE/'three-mode-poisson.npz',binary=A,source=np.asarray(Y,np.uint16))
if __name__=='__main__':run(int(sys.argv[1]),'--save' in sys.argv)

