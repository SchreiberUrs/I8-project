"""True scalar dimensions in the singly shifted Spin7 and six-plane complexes."""
from B5_soft_mixed_shift import *
from B5_soft_minimal_spectrum import tens,inv
from collections import Counter
from itertools import permutations
def sixinv(c):
    ans=0;rho=(3,1)
    for p in permutations(range(2)):
        s=(-1)**(p[1]<p[0])
        for signs in product((-1,1),repeat=2):
            w=(0,)+tuple(rho[j]-signs[j]*rho[p[j]] for j in range(2))
            ans+=s*int(np.prod(signs))*c[w]
    return ans
def run(ks):
    for g in (7,5):
        m=Mixed(ks,g);n=sum((inv if g==7 else sixinv)(tens([Counter(map(tuple,m.module(d,i).weights)) for i in range(4)])) for d in m.ds(m.degree))
        print(ks,g,'Weyl middle',n,flush=True)
        expect={(7,'large'):8,(5,'large'):15,(7,'mid'):72,(5,'mid'):264}
        assert n==expect[g,ks[1]]
if __name__=='__main__':
    run(('large','large','mid','small'));run(('large','mid','mid','mid'))

