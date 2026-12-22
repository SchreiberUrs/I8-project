"""Five majority and three minority fields on exact nine-spinor simple two-color backgrounds."""
from affine_clebsch_minority import *
from composite_clebsch_scalar import jet
from two_color_jets import mod as general_mod
def colored(n,first,kind,K):
    rng=np.random.default_rng(628501+101*first);f={I:rng.integers(-1,2,n,np.int64) for d in range(1,8) for I in inds(d)}
    if kind=='full':g=jet(f,rng)
    else:
        f0={():0,**f};sq={I:sum(m*f0[x]*f0[y] for x,y,m in cuts(I)) for I in f0}
        v=(0,1,0,0)
        def toric(I):
            return sum(m*(f0[x]+sq[x])*int(all(i==1 for i in y)) for x,y,m in cuts(I))
        g={I:toric(I) for I in f}
    D=[]
    for d in range(7):
        z=np.zeros((K+1,n,len(inds(d)),6),np.int64)
        for j,I in enumerate(inds(d)):
            for l,(a,b) in enumerate(pairs):
                for t,s in enumerate((f,g)):
                    if b==t:z[t,:,j,dual[l]]=int(sgn[l])*s[tuple(sorted(I+(a,)))]
                    if a==t:z[t,:,j,dual[l]]=-int(sgn[l])*s[tuple(sorted(I+(b,)))]
        D.append(z)
    return D
if __name__=='__main__':
    import affine_clebsch_minority as calc
    calc.make=colored
    # Simplicity allows the shorter endpoint binary. Cross-check the physical proper roots at one batch.
    q=colored(3,0,sys.argv[2],3);assert np.array_equal(mod(q,1009),general_mod(q,1009))
    calc.run(int(sys.argv[1]),sys.argv[2],3,'--save' in sys.argv)

