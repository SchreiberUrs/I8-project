"""Independent small topology enumeration, one-loop forests and bracket counts."""
from collections import Counter
from itertools import permutations, combinations_with_replacement
from math import comb, factorial
import json
from pathlib import Path

WORK = Path(__file__).resolve().parent


def canonical(labels, edges):
    # Distinct nonempty external label masks distinguish their vertices.
    # Only permute groups of empty-mask vertices.
    fixed = sorted((m,v) for v,m in enumerate(labels) if m)
    empty = tuple(v for v,m in enumerate(labels) if not m)
    masks = tuple([m for m,v in fixed] + [0]*len(empty))
    def signature(order):
        pos = {v:i for i,v in enumerate([v for m,v in fixed]+list(order))}
        return tuple(sorted(tuple(sorted((pos[u],pos[v]))) for u,v in edges))
    return masks, min(map(signature, permutations(empty)))


def generate():
    current = {canonical((0,0), [(0,1)]*3), canonical((0,), [(0,0)]*2)}
    counts = {}
    for n in range(1,6):
        bit = 1<<(n-1)
        after = set()
        for labels,edges in current:
            for i in range(len(labels)):
                lab = list(labels)
                lab[i] |= bit
                after.add(canonical(lab,edges))
            for edge in set(edges):
                # Insert a new three-valent vertex on the chosen internal edge.
                u,v = edge
                new = len(labels)
                es = list(edges)
                es.remove(edge)
                es += [(u,new),(new,v)]
                after.add(canonical(labels+(bit,),es))
        current = after
        counts[n] = len(after)
    return counts


def polygons(m):
    # S(m,k) partitions the external labels onto k nonempty vertices.
    stirling = [1] + [0]*m
    for _ in range(m):
        stirling = [0] + [k*stirling[k] + stirling[k-1] for k in range(1,m+1)]
    return sum(stirling[k]*(1 if k<=2 else factorial(k-1)//2) for k in range(1,m+1))


def main():
    exact = json.loads((WORK/'A0002-exact.json').read_bytes())
    small = generate()
    assert all(v==exact['graphs'][str(n)]['all'] for n,v in small.items())
    polys = [0] + [polygons(i) for i in range(1,13)]
    certificates = {}
    for n in range(1,12):
        labeled_pairs = sum(comb(n,k)*polys[k+1]*polys[n-k+1] for k in range(1,n))
        no_tadpoles = sum(comb(n,k)*(polys[k+1]-1)*(polys[n-k+1]-1) for k in range(1,n))
        assert not labeled_pairs%2 and not no_tadpoles%2
        certificates[n] = dict(one_loop=polys[n], marked_one_loop=polys[n+1],
                               unordered_one_loop_bracket_pairs=labeled_pairs//2,
                               bracket_pairs_without_bare_tadpoles=no_tadpoles//2)
    print(json.dumps(dict(independent_small_counts=small, counts=certificates),indent=2))


if __name__ == '__main__':
    main()
