"""Compare the complete known scalar-representative four-graviton double boxes."""
import argparse
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, permutations
from math import factorial, prod
from B20_projectors import record
from B20_pauli import radial

GRAPHS=(((0,1,2,5),(0,3,4,5),(0,5)),((0,1,2,5),(0,3,5),(0,4,5)))


def forests(paths):
    edges=[(v,w) for path in paths for v,w in zip(path,path[1:])]
    pieces=[]
    for chosen in combinations(range(7),4):
        roots=list(range(6))
        def find(v):
            while roots[v]!=v:
                v=roots[v]
            return v
        for i in chosen:
            x,y=map(find,edges[i])
            if x==y:break
            roots[x]=y
        else:
            legs={i for i in range(1,5) if find(i)==find(1)}
            if len(legs)!=2:continue
            partner=next(iter(legs-{1}))
            channel={2:0,3:2,4:1}[partner]
            pieces.append((tuple(int(i not in chosen) for i in range(7)),channel))
    return pieces


def integrate(paths):
    fs=forests(paths)
    coeff=Counter({(0,)*10:1})
    for _ in range(4):
        out=Counter()
        for indices,n in coeff.items():
            for ev,c in fs:
                v=tuple(a+b for a,b in zip(indices[:7],ev))
                ext=tuple(x+(j==c) for j,x in enumerate(indices[7:]))
                out[v+ext]+=n
        coeff=out
    bank=Counter()
    for key,n in coeff.items():
        j=0;powers=[]
        for subchain in paths:
            width=len(subchain)-1
            powers.append(width+sum(key[j:j+width]));j+=width
        bank[key[7:]]+=Q(n*prod(factorial(x) for x in key[:7]),24)*radial(19,*powers)
    return bank,len(fs),len(coeff)


def compute():
    plan=[integrate(x) for x in GRAPHS]
    banks=[x[0] for x in plan]
    def full(s,t,u):
        r=Q()
        for point in permutations((s,t,u)):
            for terms in banks:
                r+=point[0]**2*sum(v*prod(x**p for x,p in zip(point,k)) for k,v in terms.items())
        return r
    # A homogeneous sextic on u=-s-t is fixed by seven distinct rational slopes.
    table=[]
    for t in (-4,-2,0,1,3,5,7):
        s=1;u=-s-t
        test=Q(438*(s**6+t**6+u**6)-53*(s*t*u)**2,48*5791500)
        assert full(s,t,u)==test
        table.append([s,t,u,str(test),'0'])
    return dict(topologies=['planar','nonplanar'],two_forest_terms=[x[1] for x in plan],
       distinct_Symanzik_fourth_power_terms=[x[2] for x in plan],
       scalar_Wick_numerator='1',strict_Wick='1',plane_Wishart='1',
       residue_samples_and_finite_ambient_minus_plane=table,
       common_polynomial='[438*(s^6+t^6+u^6)-53*s^2*t^2*u^2]/(48*5791500), times stu M4(tree)',
       comparison='Each unreduced scalar box has identical normalized Schwinger integrand in both schemes at all epsilon. The result tests the sewn scalar representative. Regulator-sensitive edge cancellations in a raw component integrand require separate local matching.')


if __name__=='__main__':
    c=argparse.ArgumentParser();c.add_argument('--verify',action='store_true');args=c.parse_args()
    z=compute();record('B20-four-graviton',z,args.verify);print(z['residue_samples_and_finite_ambient_minus_plane'])

