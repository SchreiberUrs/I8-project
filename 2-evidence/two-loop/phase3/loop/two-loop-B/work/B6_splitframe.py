"""A signed split weight basis in the unit complex octonionic triality frame."""
from B6_unit_3321 import lift,sgn
from B6_compact_3321 import geometry
from B5_soft_clifford_modules import O,B,masks
from itertools import permutations,product,combinations
from functools import cache
import numpy as np,json
@cache
def coord():
    om,_=geometry();mm=masks(8,2)
    # The generators are vectors in the low slot. lift supplies twice
    # their complex coordinates. Use Gaussian-integer arithmetic, packed
    # in complex128 only for sums/products of integral size below 2^53.
    qs=np.zeros((7,28),dtype=np.complex128)
    for a,f in enumerate(om):
        for k,v in f.items():
            for m,p,s in lift(k):qs[a,mm.index(m)]+=v*s*1j**p
    H=qs.T@qs.conj();assert np.array_equal(qs.conj()@qs.T,16*np.eye(7))
    # Wedge-square vector transform. Index 0..3 is a choice of one member
    # of each split Witt pair, selected by m<4. Gauge-set its first phase.
    pairs=list(combinations(range(8),2));ab=np.array(pairs)
    signs=np.array([int(B[i,i^7]) for i in range(4)])
    for ord0 in permutations(range(4)):
        for flips in product((0,1),repeat=4):
            ps=[2*u+f for u,f in zip(ord0,flips)]
            perm=ps+[v^1 for v in ps[::-1]]
            ix=[mm.index((1<<perm[i])|(1<<perm[j])) for i,j in pairs];pm=np.array([1 if perm[i]<perm[j] else -1 for i,j in pairs])
            for args in product((1,-1,1j,-1j),repeat=3):
                g=np.array((1,*args));g=np.r_[g,(signs/g)[::-1]]
                vals=O*(g[ab[:,0]]*g[ab[:,1]]*pm)
                r=np.zeros((7,28),complex);r[:,ix]=vals
                if np.array_equal(H@r.T,16*r.T):
                    assert all(g[i]*g[i^7]==int(B[i,i^7]) and perm[i^7]==perm[i]^1 for i in range(8))
                    return perm,[(1,1j,-1,-1j).index(v) for v in g]
    raise ValueError('no unit Witt isometry in searched frame')
if __name__=='__main__':print(coord())

