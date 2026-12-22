"""Finite Fourier canonical shear of two arbitrary spectra on complementary symplectic two-planes."""
from three_mode_poisson import np,inds,hc,calc,cuts,Projection,pivots,P
from math import comb
from time import monotonic
import sys
def sample(it,modes,maxpow):
    rng=np.random.default_rng(73753+167*it);k=[[],[]];c=[[],[]];w=np.array([-1,-1,1,1],np.int64);z=int(rng.integers(1,P))
    for side in range(2):
        for j in range(modes if isinstance(modes,int) else modes[side]):
            t=int(rng.integers(0,maxpow+1));x=int(rng.integers(1,P));a=int(rng.integers(1,P))
            q=np.zeros(4,np.int64);q[side]=t-x;q[2+side]=x
            for i in range(t+1):k[side].append((q+i*w)%P);c[side].append(a*comb(t,i)*pow(z,i,P)%P)
    return k,c
def derivatives(samples,side):
    n=len(samples);nwave=max(len(a[0][side]) for a in samples)
    k=np.zeros((n,nwave,4),np.int64);weight=np.zeros((n,nwave),np.int64)
    for j,(ks,cs) in enumerate(samples):
        v=ks[side];k[j,:len(v)]=v;weight[j,:len(v)]=cs[side]
    D={():weight}
    for d in range(1,8):
        for I in inds(d):D[I]=D[I[:-1]]*k[:,:,I[-1]]%P
    return {I:v.sum(axis=1)%P for I,v in D.items() if I}
def run(n,modes,maxpow):
    pr=Projection(P);A=[];Y=[];st=monotonic()
    for i in range(0,n,12):
        samples=[sample(j,modes,maxpow) for j in range(i,min(i+12,n))];jets=tuple(derivatives(samples,s) for s in range(2))
        if i==0:
            from lagrangian_clebsch_jets import bracket_check
            bracket_check(*jets)
        a,y=calc(jets,P);A.append(a);Y.extend(y)
    A=np.vstack(A);b,u=pr.project(A);col=pivots(np.column_stack((b,u,Y)),P)[0]
    print('finite common shear',n,'base modes per scalar',modes,'max exponent',maxpow,'binary rank',len(pivots(A,P)[0]),'upper rank incl source',len(col),'source independent',430 in col,'nonzero samples',np.count_nonzero(Y),'seconds',round(monotonic()-st,1),flush=True)
    if '--save' in sys.argv:np.savez_compressed(hc.HERE/('finite-poisson-shear-%d-%d.npz'%(modes,maxpow)),binary=A,source=np.asarray(Y,np.uint16))
if __name__=='__main__':
    if '--scan' in sys.argv:
        for m,k in (((2,3),1),((3,3),1),((2,3),2),((3,3),2),((2,2),4)):run(int(sys.argv[1]),m,k)
    else:run(*map(int,sys.argv[1:4]))



