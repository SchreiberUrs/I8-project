"""Branch eight-plane jets to O(4) and the positive even normal angular momenta."""
from math import lcm
import argparse
import numpy as np

from B18_flags import conjugate, publish
from B18_characters import cyc, eligible, registry, scalar_dim, Schur


def project(N,M,p,twist,keys):
    rt=cyc(N,p);rz=cyc(M,p);unit_i=cyc(4,p)[1]
    zz=np.append(rz,unit_i)
    iz=np.append(rz[(-np.arange(M))%M],-unit_i%p)
    total=np.zeros(len(keys),dtype=np.int64)
    # Spin-J multiplicities on the axial weight zero line. For integer J, the
    # order-four torus element has trace (-1)^J. 2*w_2-w_0 subtracts the singlet.
    acc=(zz*zz+iz*iz-1)%p
    acc[-1]=M
    sites=N if twist else N*N
    for start in range(0,sites,96):
        ix=np.arange(start,min(start+96,sites));b=len(ix)
        if twist:
            x=ix
            measure=(1-rt[2*x%N])%p
            V=np.stack((rt[x],rt[-x%N],np.ones_like(x),(-np.ones_like(x))%p))
            u=rt[(pow(2,-1,N)*x)%N];iu=rt[(-pow(2,-1,N)*x)%N]
            spin=np.stack((u,iu,-u%p,-iu%p))
        else:
            x,y=ix//N,ix%N
            measure=(1-rt[2*x%N])*(1-rt[2*y%N])%p
            V=rt[np.stack((x+y,x-y,y-x,-x-y))%N]
            spin=rt[np.stack((x,-x,y,-y))%N]
        F=np.concatenate(((spin[:,:,None]*zz[None,None,:]%p).reshape(4,-1),
                          (spin[:,:,None]*iz[None,None,:]%p).reshape(4,-1)))
        chars=Schur.of(F,p)
        vectors=Schur.of(V,p)
        bodies={}
        for i,(mu,nu) in enumerate(keys):
            if mu not in bodies:
                z=chars(conjugate(mu)).reshape(b,M+1)
                bodies[mu]=(z@acc%p)*measure%p
            total[i]+=int((bodies[mu]*vectors(nu)%p).sum())%p
    return total%p*pow(2*sites*M,-1,p)%p


def compute():
    keys,_=registry()
    bound=max(scalar_dim(conjugate(mu),8)*scalar_dim(nu,4) for mu,nu in keys)
    components=[];logs=[]
    for twist in (False,True):
        N,M=37,31;mod=1;value=np.zeros(len(keys),dtype=object);used=[]
        for p in eligible(lcm(N,M,4)):
            y=project(N,M,p,twist,keys).astype(object)
            value+=mod*((y-value)*pow(mod,-1,p)%p)
            mod*=p;used.append(p)
            if mod>2*bound:break
        value=np.array([int(x-mod if x>mod//2 else x) for x in value],dtype=np.int64)
        assert all(abs(int(x))<=bound for x in value)
        N2,M2=41,37;p2=next(eligible(lcm(N2,M2,4)))
        assert np.array_equal(value%p2,project(N2,M2,p2,twist,keys))
        components.append(value);logs.append([used,str(mod),p2])
        print('Eight-plane angular trace',twist,flush=True)
    out=[]
    for i,(mu,nu) in enumerate(keys):
        a,b=[int(c[i]) for c in components]
        assert a>=abs(b) and (a+b)%2==0
        out.append([list(mu),list(nu),a,b,(a+b)//2])
    return {'rows':out,'grids':[[37,31],[41,37]],'reconstructions':logs,'dimension_majorant':bound}


if __name__=='__main__':
    cli=argparse.ArgumentParser()
    cli.add_argument('--verify',action='store_true')
    verify=cli.parse_args().verify
    publish('B18-eight-characters.json',compute(),verify)

