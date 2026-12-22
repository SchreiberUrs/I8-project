"""Translation-invariant shifted Pfaffian-one jets in three horizontal variables and a spectator."""
from clebsch_jet_probe import np,inds,cuts,pairs,dual,sgn
from itertools import combinations_with_replacement
from functools import cache
@cache
def ix(d):return list(combinations_with_replacement(range(3),d))
def ext(I,i):return tuple(sorted(I+(i,)))
def raw(n,first):
    rng=np.random.default_rng(29347+211*first)
    u={};w={};f={};b={};zero=np.zeros(n,dtype=object);one=np.ones(n,dtype=object)
    for d in range(1,8):
        for I in ix(d):
            u[I]=rng.integers(-1,2,n).astype(object) if d>1 else (one if I==(1,) else zero)
            w[I]=rng.integers(-1,2,n).astype(object) if d>1 else (one if I==(2,) else zero)
            if 0 not in I:f[I]=rng.integers(-1,2,n).astype(object) if d>1 else zero
    for d in range(7):
        for I in ix(d):
            v=[zero.copy() for j in range(3)]
            for a,c,m in cuts(I):
                for j in range(3):
                    k=(j+1)%3;l=(j+2)%3
                    v[j]+=m*(u[ext(a,k)]*w[ext(c,l)]-u[ext(a,l)]*w[ext(c,k)])
            b[I]=v
            h=one.copy() if d==0 else zero.copy()
            for a,c,m in cuts(I):
                if a:h-=m*sum(b[a][j]*f[ext(c,j)] for j in range(3))
            f[ext(I,0)]=h
    R=[]
    for d in range(7):
        z=np.zeros((n,len(inds(d)),6),dtype=object)
        for k,I in enumerate(inds(d)):
            if 3 in I:continue
            for j,(a,c) in enumerate(pairs):
                if c==3:z[:,k,dual[j]]=int(sgn[j])*f[ext(I,a)]
                else:z[:,k,dual[j]]=int(sgn[j])*(1 if (c-a)==1 else -1)*b[I][3-a-c]
        R.append(z)
    return R
if __name__=='__main__':
    from heavenly_detector import check
    from double_poisson_slice import evaluate
    from proper_binary import proper
    R=raw(6,0);check(R);assert np.array_equal(evaluate(R,1009),proper(R,1009))
    print('six jets: all constant-Pfaffian derivatives and physical binary identities verified')

