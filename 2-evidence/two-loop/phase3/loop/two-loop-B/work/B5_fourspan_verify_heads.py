"""Exact C3 weight multiplicities and integral lift checks for the four-plane certificates."""
from functools import cache
from itertools import product,permutations
import B5_fourspan_lowering as L
from B5_sixplane_11_sizes import ARCH
from seven_sixspan_hidden_contacts import mult
import json
E=L.E
rho=(3,2,1)
def simple(w):
    if sum(w)%2:return None
    return (w[0],w[0]+w[1],sum(w)//2)
def roots():
    result=[]
    for i in range(3):
        v=[0]*3;v[i]=2;result.append(simple(v))
        for j in range(i+1,3):
            for d in (-1,1):
                v=[0]*3;v[i]=1;v[j]=d;result.append(simple(v))
    return result
positive=roots()
@cache
def part(k,t):
    if min(t)<0:return 0
    if not k:return int(not any(t))
    return part(k-1,t)+part(k,tuple(x-y for x,y in zip(t,positive[k-1])))
@cache
def coeff(nu,w):
    lam=tuple(x+y for x,y in zip(nu,rho));n=0
    for perm in permutations(range(3)):
        phase=(-1)**sum(x>y for j,x in enumerate(perm) for y in perm[j+1:])
        for e in product((1,-1),repeat=3):
            t=simple(tuple(e[i]*lam[perm[i]]-w[i]-rho[i] for i in range(3)))
            if t is not None:n+=phase*e[0]*e[1]*e[2]*part(9,t)
    return n
def run():
    sizes=json.loads((ARCH/'seven-gram-even-chiral-channels.json').read_bytes())
    for rec in sizes:
        nu=tuple(rec['nu']);hs=[]
        for n in (4,8,12):
            expected=mult((4,)*((n-4)//4)+(2,2),nu)
            total=len(E.basis(n,nu));assert total==expected
            if n==12:
                oth=len(E.basis(n,nu,even=-1));even=len(E.basis(n,nu,even=1))
                assert even+oth==total
                hs.append(even)
            else:hs.append(total)
        assert hs==rec['dimensions']
        ws=[w for w in product(range(-4,5),repeat=3) if w[0]>=w[1]>=w[2] and L.valid(nu,w)]
        ns=[len(L.module(nu,w)) for w in ws]
        assert ns==[coeff(nu,w) for w in ws]
        print(nu,hs,'weight checks',len(ws),sum(ns),flush=True)
if __name__=='__main__':run()
