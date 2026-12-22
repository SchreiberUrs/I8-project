"""Recompute the D=11 four-graviton pole from the two double-box graphs."""
from fractions import Fraction as F
from itertools import combinations,combinations_with_replacement,permutations
from math import factorial as fact,prod,comb
from collections import Counter,defaultdict
from pathlib import Path
from hashlib import sha256
import json
from A0004_tensor import radial

def graph(paths):
    edges=[]
    for path in paths:
        for a,b in zip(path,path[1:]):
            edges.append((a,b))
    channel={frozenset((1,2)):0,frozenset((2,3)):1,frozenset((1,3)):2}
    channel.update({frozenset({1,2,3,4}-k):v for k,v in list(channel.items())})
    terms=[]
    for deleted in combinations(range(7),3):
        groups=[{i} for i in range(6)]
        for idx,(a,b) in enumerate(edges):
            if idx in deleted:
                continue
            x=next(v for v in groups if a in v)
            y=next(v for v in groups if b in v)
            if x!=y:
                groups.remove(y)
                x.update(y)
        if len(groups)!=2:
            continue
        inv=channel.get(frozenset(groups[0]&{1,2,3,4}))
        if inv is not None:
            terms.append((deleted,inv))
    return terms

def box(paths):
    terms=graph(paths)
    p=defaultdict(F)
    widths=[len(path)-1 for path in paths]
    for choices in combinations_with_replacement(range(len(terms)),4):
        e=[0]*7
        kin=[0]*3
        for u in choices:
            edges,inv=terms[u]
            kin[inv]+=1
            for k in edges:
                e[k]+=1
        pos=0
        powers=[]
        for width in widths:
            powers.append(width+sum(e[pos:pos+width]))
            pos+=width
        # Fourth Taylor coefficient divides the multi-index multinomial by 4!.
        mult=prod(fact(j) for j in Counter(choices).values())
        p[tuple(kin)]+=F(prod(fact(j) for j in e),mult)*radial(19,*powers)
    return dict(p),len(terms),comb(len(terms)+3,4)

def evaluate(p,kin):
    return sum(c*prod(v**i for v,i in zip(kin,inds)) for inds,c in p.items())

def main():
    pd,pterms,pcost=box([(0,1,2,5),(0,3,4,5),(0,5)])
    npd,nterms,ncost=box([(0,1,2,5),(0,3,5),(0,4,5)])
    # Equality at seven distinct slopes proves the binary homogeneous sextic.
    values=[]
    for t in range(7):
        s=1
        u=-s-t
        tot=sum(x[0]**2*(evaluate(pd,x)+evaluate(npd,x)) for x in permutations((s,t,u)))
        predicted=F(438*(s**6+t**6+u**6)-53*(s*t*u)**2,48*5791500)
        assert tot==predicted,(s,t,u,tot,predicted)
        values.append(str(tot))
    print(json.dumps(dict(input='Bern et al., hep-th/9802162v2, (4.2), compare (4.3)',
          script_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
          planar_two_forest_terms=pterms,nonplanar_two_forest_terms=nterms,
          planar_degree_four_terms=pcost,nonplanar_degree_four_terms=ncost,
          planar={str(k):str(v) for k,v in pd.items()},
          nonplanar={str(k):str(v) for k,v in npd.items()},
          residues_s1_t0_to_6_over_pi=values),indent=2))

if __name__=='__main__':
    main()
