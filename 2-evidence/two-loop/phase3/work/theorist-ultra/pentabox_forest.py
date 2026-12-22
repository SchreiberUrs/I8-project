"""All permutations of the transverse five-graviton candidate, in its published normalization."""
import argparse
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import cache
from hashlib import sha256
from itertools import combinations, combinations_with_replacement, permutations, product
import json
from math import factorial, prod
from pathlib import Path
from time import perf_counter

from pentabox_vector import DATA, gram

ROOT = Path(__file__).resolve().parent
PAIRS = list(combinations(range(5),2))
# Each path starts at the same hub and ends at the other. Labels are 0 to 4.
LAYOUTS = (((0,1,2),(4,3),()), ((0,1,2),(4,),(3,)), ((0,1),(2,3),(4,)))
PERMS = list(permutations(range(5)))


def verify_tensor():
    coefficients=json.loads(DATA.read_text(encoding='utf-8'))['specialized']
    basis=[gram([int(i==j) for i in range(5)]) for j in range(5)]
    for i,j in PAIRS:
        actual={tuple(m):F(c) for m,c in coefficients[str(i)+str(j)]}
        expected=Counter()
        for a,b in product(range(5),repeat=2):
            expected[tuple(sorted((a,b,3)))]+=basis[a][i][j]*basis[b][i][j]
        assert actual=={k:v for k,v in expected.items() if v}


@cache
def half(n):
    if n==0:
        return F(1)
    if n>0:
        return (n-F(1,2))*half(n-1)
    return half(n+1)/(n+F(1,2))


@cache
def radial(dim, counts):
    assert sum(counts)==dim
    k=(dim-1)//2
    return prod(half(k-a)/factorial(a-1) for a in counts)/(2*half(k))


def forests(paths):
    edges=[edge for path in paths for edge in zip((5,)+path,path+(6,))]
    terms=[]
    for cut in combinations(range(8),3):
        groups=[{j} for j in range(7)]
        for k,(a,b) in enumerate(edges):
            if k in cut:
                continue
            X=next(g for g in groups if a in g)
            Y=next(g for g in groups if b in g)
            if X!=Y:
                groups.remove(Y)
                X.update(Y)
        if len(groups)!=2:
            continue
        masks=[sorted(g.intersection(range(5))) for g in groups]
        small=min(masks,key=len)
        if len(small)==2:
            terms.append((cut,PAIRS.index(tuple(small))))
    return terms


def scalar_kernels(paths):
    """Collect the scalar poles for each of the three path-time insertions."""
    slots=[i for i,path in enumerate(paths) for _ in range(len(path)+1)]
    terms=forests(paths)
    kernel=defaultdict(lambda:[F(0),F(0),F(0)])
    for choice in combinations_with_replacement(range(len(terms)),4):
        e=[0]*8
        variables=[]
        for idx in choice:
            cut,channel=terms[idx]
            variables.append(channel)
            for edge in cut:
                e[edge]+=1
        counts=[sum(1+v for j,v in enumerate(e) if slots[j]==i) for i in range(3)]
        scale=F(prod(factorial(v) for v in e),prod(factorial(v) for v in Counter(choice).values()))
        k=kernel[tuple(sorted(variables))]
        for i in range(3):
            raised=tuple(v+int(h==i) for h,v in enumerate(counts))
            k[i]+=scale*counts[i]*radial(21,raised)
    return {m:c for m,c in kernel.items() if any(c)},len(terms)


def make_kernels():
    out=[]
    for layout in LAYOUTS:
        table,n=scalar_kernels(layout)
        from math import lcm
        den=lcm(*(c.denominator for row in table.values() for c in row))
        # evaluating integer polynomials avoids rational normalization in the permutation sum.
        out.append((den,[(m,[int(den*c) for c in row]) for m,row in table.items()],n))
    return out


def evaluate(kernels, adjacent, plus=(0,1)):
    s=gram(adjacent)
    part=[0]*3
    for order in PERMS:
        vals=[2*s[order[i]][order[j]] for i,j in PAIRS]
        c1=s[order[3]][order[4]]
        c2=s[order[2]][order[3]]
        d2=s[order[0]][order[1]]
        for t,(den,tab,n) in enumerate(kernels):
            x,y=(c1,0) if t<2 else (c2,d2)
            bypath=(y*y,x*x,(x-y)**2)
            for (i,j,k,l), row in tab:
                part[t]+=vals[i]*vals[j]*vals[k]*vals[l]*sum(a*b for a,b in zip(bypath,row))
    # 1/2 from the loop covariance; 1/2,1/4,1/4 from graph automorphisms.
    sextics=[F(v,den*aut*2) for v,(den,_,_),aut in zip(part,kernels,(2,4,4))]
    charged=s[plus[0]][plus[1]]**4
    return sextics,charged*sum(sextics)


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--save',action='store_true')
    args=parser.parse_args()
    verify_tensor()
    start=perf_counter()
    kernels=make_kernels()
    print('forest sizes:',[(n,len(t)) for _,t,n in kernels],flush=True)
    prep=perf_counter()-start
    examples=[]
    for adj in ((1,2,3,4,5),(7,-4,6,11,-3),(2,5,-7,3,8),(1,1,1,1,1),(1,2,-3,0,0)):
        part,value=evaluate(kernels,adj)
        s=gram(adj)
        rev=[1,0,4,3,2]
        t=[s[rev[i]][rev[(i+1)%5]] for i in range(5)]
        p2,v2=evaluate(kernels,t)
        assert p2==part and v2==value
        examples.append(dict(adjacent=adj,sextics=[str(v) for v in part],charged_without_pi=str(value)))
    out=dict(script_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
             reduced_tensor_sha256=sha256(DATA.read_bytes()).hexdigest(),
             source='Mafra and Schlotterer, arXiv:1505.02746 eqs. (4.3), (4.9), (4.10), (4.14), (4.16)',
             normalization='positive log(gN/gM) strict pole divided by pi*v.(Pi_N-Pi_M).v, u.v=1; s_ij=k_i.k_j',
             forest_terms=[n for _,_,n in kernels], monomials=[len(t) for _,t,_ in kernels],
             scalar_kernels=[dict(den=str(den),terms=[[*m,*map(str,row)] for m,row in tab]) for den,tab,_ in kernels],
             examples=examples)
    if args.save:
        (ROOT/'pentabox-forest.json').write_text(json.dumps(out,separators=(',',':'))+'\n',encoding='utf-8')
    print('exact examples',examples,'compile s',round(prep,3),'total s',round(perf_counter()-start,3))

if __name__=='__main__':
    main()

