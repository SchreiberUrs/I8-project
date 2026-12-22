"""Probe arbitrary finite Clebsch spectra with one scalar or its dependence restricted to a two-plane."""
from clebsch_jet_probe import np,hc,inds,calc
from clebsch_upper_projection import Projection,pivots
from time import monotonic
import sys
def scalars(n,first,nf,ng):
    rng=np.random.default_rng(39929+193*first);out=[];p=1009
    for s,N in enumerate((nf,ng)):
        k=rng.integers(1,p,(n,N,4),np.int64)
        if not s:k[:,:,2:]=0
        c=rng.integers(1,p,(n,N),np.int64);dct={():c}
        for d in range(1,8):
            for I in inds(d):dct[I]=dct[I[:-1]]*k[:,:,I[-1]]%p
        out.append({I:v.sum(axis=1)%p for I,v in dct.items() if I})
    return out
def run(n,nf,ng,save):
    st=monotonic();L=[];Y=[]
    for j in range(0,n,12):
        a,y=calc(scalars(min(12,n-j),j,nf,ng),1009);L.append(a);Y.extend(y)
    A=np.vstack(L);pr=Projection(1009);b,u=pr.project(A);m=np.column_stack((b,u,Y));k=pivots(m,1009)[0]
    print('Clebsch plane scalar',nf,'by',ng,'rows',n,'raw',len(pivots(A,1009)[0]),'comparison',len(k),'source adds',430 in k,'elapsed',round(monotonic()-st,1),flush=True)
    if save:np.savez_compressed(hc.HERE/('simple-seed-%d-%d.npz'%(nf,ng)),binary=A.astype(np.uint16),source=np.asarray(Y,np.uint16))
if __name__=='__main__':run(*map(int,sys.argv[1:4]),'--save' in sys.argv)

