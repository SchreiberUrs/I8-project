"""Finite scalar spectra for the protected five-to-three cubic, with an independently variable majority vector."""
from simple_two_color_cubic import *
from clebsch_jet_probe import inds,cuts,dual,sgn,pairs,source_graphs
def samples(n,first,N):
    out=[]
    for j in range(first,first+n):
        rng=np.random.default_rng(128371+71*j);e=np.eye(4,dtype=np.int64);k=[e[0],e[2],e[3]][:N]
        k+=list(rng.integers(-1,2,(max(0,N-len(k)),4)))
        if '--fixed' in sys.argv and N==4:k[-1]=np.array((1,2,3,4))
        amps=rng.integers(1,5,N);u=rng.integers(-2,3,4);out.append((np.asarray(k),amps,u))
    return out
def fourier(n,first,kind,K):
    N=int(kind.split('-')[-1]);S=samples(n,first,N);k=np.stack([x[0] for x in S]);amp=np.stack([x[1] for x in S]);u=np.stack([x[2] for x in S]);v=np.array((0,1,0,0))
    ks=np.concatenate((k+v,np.reshape(k[:,:,None,:]+k[:,None,:,:]+v,(n,N*N,4))),axis=1)
    cc=np.concatenate((amp,np.reshape(amp[:,:,None]*amp[:,None,:],(n,N*N))),axis=1)
    def deriv(h,c,I):return np.sum(np.prod(h[:,:,list(I)],axis=2)*c,axis=1)
    f={I:deriv(k,amp,I) for d in range(1,8) for I in inds(d)}
    b={I:deriv(ks,cc,I) for d in range(1,8) for I in inds(d)};D=[]
    for d in range(7):
        z=np.zeros((K+1,n,len(inds(d)),6),np.int64)
        for j,I in enumerate(inds(d)):
            for l,(a,g) in enumerate(pairs):
                ia=tuple(sorted(I+(a,)));ig=tuple(sorted(I+(g,)))
                z[0,:,j,dual[l]]=int(sgn[l])*(f[ia]*u[:,g]-f[ig]*u[:,a]);z[1,:,j,dual[l]]=int(sgn[l])*(b[ia]*v[g]-b[ig]*v[a])
        D.append(z)
    return D
if __name__=='__main__':
    import affine_clebsch_minority as calc
    calc.make=fourier;calc.run(int(sys.argv[1]),('fixed-' if '--fixed' in sys.argv else 'few-')+str(int(sys.argv[2])),3,'--save' in sys.argv)


