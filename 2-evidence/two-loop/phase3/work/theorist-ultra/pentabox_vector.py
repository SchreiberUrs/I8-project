"""Reconstruct the five transverse gluon specialization of the public pure-spinor tensor."""
import argparse
from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, permutations
import json
from math import prod
from pathlib import Path
import re
import urllib.request

ROOT = Path(__file__).resolve().parent
URL = 'https://www.southampton.ac.uk/~crm1n16/Tm_1%2C2%2C3%7C4%2C5.h'
DIGEST = 'a843cc72f4d484efaf284d9f480267b79f27246822249042a19e0282bbf01aeb'
DATA = ROOT / 'pentabox-vector.json'
PAIRS = ((0,1),(1,2),(2,3),(3,4),(0,4))


def extract(raw):
    assert sha256(raw).hexdigest() == DIGEST
    kept = []
    for line in raw.decode().splitlines():
        line = line.strip().replace(' ', '')
        if not line.startswith(('+','-')):
            continue
        if re.search(r'k[1-5]\.e[1-5]|e_\(', line):
            continue
        head, tail = line[0], line[1:]
        scalar = Fraction(1 if head == '+' else -1)
        index, pairs, powers = None, [], []
        for term in tail.split('*'):
            if re.fullmatch(r'[1-9][0-9]*(/[1-9][0-9]*)?',term):
                scalar *= Fraction(term)
            elif re.fullmatch(r'e[1-5]\(m\)',term):
                index = int(term[1])-1
            elif re.fullmatch(r'e[1-5]\.e[1-5]',term):
                pairs.append((int(term[1])-1,int(term[4])-1))
            elif re.fullmatch(r'ss[1-5][1-5](\^[1-3])?',term):
                pair = tuple(sorted((int(term[2])-1,int(term[3])-1)))
                powers.extend([PAIRS.index(pair)] * (int(term[5]) if len(term)>4 else 1))
            else:
                raise ValueError(term)
        assert sorted([index]+[i for pair in pairs for i in pair]) == list(range(5))
        assert len(powers)==3
        kept.append((scalar,index,pairs,tuple(sorted(powers))))
    assert len(kept)==95
    specialized = {}
    for uv in combinations(range(5),2):
        polynomial = defaultdict(Fraction)
        for scalar,index,pairs,powers in kept:
            if all((i in uv) != (j in uv) for i,j in pairs):
                assert index not in uv
                polynomial[powers] += scalar
        specialized[''.join(map(str,uv))] = [[list(k),str(c)] for k,c in sorted(polynomial.items()) if c]
    return specialized


def gram(adjacent):
    """s_ij = k_i dot k_j, with k_i^2=0 and sum k_i=0."""
    s = [[0]*5 for _ in range(5)]
    for i, a in enumerate(adjacent):
        j=(i+1)%5
        s[i][j]=s[j][i]=a
    for i in range(5):
        j=(i+2)%5
        s[i][j]=s[j][i]=adjacent[(i+3)%5]-adjacent[i]-adjacent[(i+1)%5]
    assert all(sum(row)==0 for row in s)
    return s


def vector(poly, legs, s, plus=(0,1)):
    adjacent = [s[legs[i]][legs[j]] for i,j in PAIRS]
    uv = ''.join(str(i) for i,x in enumerate(legs) if x in plus)
    return sum(Fraction(c)*prod(adjacent[j] for j in powers) for powers,c in poly[uv])


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--refresh',action='store_true')
    args=parser.parse_args()
    if args.refresh:
        poly=extract(urllib.request.urlopen(URL,timeout=30).read())
    else:
        poly=json.loads(DATA.read_text(encoding='utf-8'))['specialized']
    checks=0
    for adjacent in ((1,2,3,4,5),(7,-4,6,11,-3),(2,5,-7,3,8)):
        s=gram(adjacent)
        by_pair={}
        for order in permutations(range(5)):
            key=tuple(sorted(order[-2:]))
            value=vector(poly,order,s)
            assert value==by_pair.setdefault(key,value)
            checks+=1
        assert len(by_pair)==10
    receipt=dict(source=URL,source_sha256=DIGEST,script_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
                 projective_normalization='u.v=1, ssij=k_i.k_j, pure-spinor standard 2880',
                 adjacent_order=PAIRS,permutation_tests=checks,specialized=poly)
    if args.refresh:
        DATA.write_text(json.dumps(receipt,indent=2)+'\n',encoding='utf-8')
    print('passed',checks,'permutation checks; numbers of cubic monomials:',[len(v) for v in poly.values()])
    print('last site, by pair:',by_pair)

if __name__=='__main__':
    main()

