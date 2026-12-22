"""Local Ward multiplicities and three-plane trace used for the lower-data rows."""
from collections import Counter
from itertools import combinations,combinations_with_replacement,permutations


def local_spectrum(n):
    # Character of Sym^n(wedge^q C^6) and the Weyl denominator.
    result = Counter()
    shifts = [(order,(-1)**sum(i>j for i,j in combinations(order,2)))
              for order in permutations(range(6))]
    base = 16
    def encode(weight):
        return sum(x*base**i for i,x in enumerate(weight))
    for q in range(1,6):
        columns = [sum(base**i for i in chosen) for chosen in combinations(range(6),q)]
        weights = Counter(map(sum,combinations_with_replacement(columns,n)))
        for block in combinations_with_replacement(range(7),n-4):
            partition = (6,6)+tuple(reversed(block))+(0,0)
            if sum(partition) != n*q:
                continue
            dual = [sum(h>i for h in partition) for i in range(6)]
            multiplicity = 0
            for perm,sign in shifts:
                w = [h+p-i for i,(h,p) in enumerate(zip(dual,perm))]
                if min(w) >= 0 and max(w) <= n:
                    multiplicity += sign*weights[encode(w)]
            assert multiplicity >= 0
            if multiplicity:
                heights = [v+4-q for v in block]
                flavour = [sum(h>i for h in heights) for i in range(8)]
                dynkin = "".join(str(u-v) for u,v in zip(flavour,flavour[1:]))
                result[dynkin] += multiplicity
    return dict(result)


def primitive_trace(spinors):
    energy = (1,1,1,-1,-1,-1)
    def square(i,j):
        a,b = spinors[i],spinors[j]
        return energy[i]*energy[j]*(a[0]*b[1]-a[1]*b[0])
    def residual(ids):
        i,j,k = ids
        return {i:square(j,k),j:square(k,i),k:square(i,j)}
    def metric(a,b):
        return sum(e*a.get(i,0)*b.get(i,0) for i,e in enumerate(energy))
    summed_trace = triple_sum = 0
    for subset in combinations(range(6),3):
        rest = sorted(set(range(6))-set(subset))
        v,w = residual(subset),residual(rest)
        m = sum(energy[i]*energy[j]*square(i,j)**2 for i,j in combinations(subset,2))
        assert metric(v,w) == 0
        summed_trace += m*(metric(v,v)*metric(w,w)+2*metric(v,w)**2)
        triple_sum += m**3
    assert summed_trace == -triple_sum
    return summed_trace

