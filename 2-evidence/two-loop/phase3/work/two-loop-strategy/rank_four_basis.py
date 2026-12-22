"""Find and test a positive symmetric rank-four symbol basis at one prime."""
from functools import cache
from itertools import chain, permutations, combinations
import sys
from time import perf_counter
from fractions import Fraction
from rank_four_symbols import np, P, attach, echelon, determinants, fours, orbit_groups, sample, symbols, ward_rows


@cache
def label_permutations():
    return np.fromiter(chain.from_iterable(permutations(range(9))),dtype=np.uint8).reshape(-1,9)


@cache
def signed_lookup():
    table=np.zeros((9,)*4,dtype=np.int16)
    for i, idx in enumerate(fours(9),1):
        for perm in permutations(range(4)):
            sign=(-1)**sum(perm[u]>perm[v] for u,v in combinations(range(4),2))
            table[tuple(idx[list(perm)])]=sign*i
    return table


@cache
def moved_edge(edge):
    perm=label_permutations()
    return signed_lookup()[tuple(perm[:,u] for u in edge)]


def sym_value(dets, edges, modulus=P):
    # Python negative indexing reads the determinant with reversed orientation.
    term=np.ones(len(label_permutations()),dtype=np.int64)
    for a,b in zip(edges[::2],edges[1::2],strict=True):
        term=term*dets[a]*dets[b]
        if modulus:
            term %= modulus
    if modulus:
        return int(term.sum()%modulus)
    assert int(np.max(np.abs(dets)))**6 * len(term) < 2**63
    return int(term.sum())


def signed_dets(x, modulus=P):
    d=determinants(x, modulus)
    return np.r_[0,d,-d[::-1]]


def random_seed(rng):
    while True:
        # Six labelled four-brackets, each leg occurring at least twice.
        deg=np.full(9,2)
        for i in rng.integers(0,9,6):
            deg[i]+=1
        if deg.max()>6:
            continue
        tokens=np.repeat(np.arange(9),deg)
        for _ in range(55):
            rng.shuffle(tokens)
            edges=tuple(sorted(tuple(sorted(map(int,row))) for row in tokens.reshape(6,4)))
            if any(len(set(row))<4 for row in edges):
                continue
            patterns=[tuple(i for i,e in enumerate(edges) if j in e) for j in range(9)]
            if any(patterns.count(x)>1 and len(x)%2 for x in patterns):
                continue
            return edges


def discover():
    rng=np.random.default_rng(340617)
    samples=[sample(9,31017+131*i) for i in range(13)]
    ds=list(map(signed_dets,samples))
    mat=np.stack([symbols(x,True) for x in samples])
    assert len(echelon(mat)[1])==4
    chosen=[]
    for n in range(1,401):
        graph=random_seed(rng)
        edges=[moved_edge(e) for e in graph]
        col=np.asarray([sym_value(d,edges) for d in ds])[:,None]
        aug=np.column_stack((mat,col))
        if len(echelon(aug)[1])>mat.shape[1]:
            mat=aug
            chosen.append(graph)
            print("rank",mat.shape[1],"attempt",n,"seed",graph,flush=True)
            if mat.shape[1]==10:
                return chosen
    raise AssertionError("positive basis still incomplete")


FROZEN = [
    ((0,3,4,5),(0,3,4,8),(1,2,4,6),(1,2,6,7),(2,6,7,8),(4,5,6,7)),
    ((0,1,2,6),(0,1,5,7),(0,2,3,7),(0,3,4,6),(1,2,7,8),(3,4,5,8)),
    ((0,1,6,7),(0,3,6,8),(0,4,5,7),(1,2,4,8),(1,3,5,7),(2,4,5,7)),
    ((0,2,4,5),(0,3,4,6),(1,3,7,8),(1,4,5,7),(2,3,4,5),(2,3,6,8)),
    ((0,1,3,4),(0,2,3,7),(1,2,3,6),(3,4,6,8),(4,5,6,7),(5,6,7,8)),
    ((0,1,2,4),(0,1,5,7),(0,5,7,8),(2,3,5,6),(3,4,5,8),(3,6,7,8)),
]


def bounded_sample(seed):
    rng = np.random.default_rng(seed)
    axis = np.array([1,1,1,-1,-1,-1,0,0,0,0], dtype=np.int64)
    for _ in range(100):
        x = np.stack([rng.permutation(axis) for _ in range(4)], axis=1)
        if np.all(np.any(x,axis=1)):
            return x
    raise ValueError("No bounded sample")


def measure(seed,chosen,exact=False):
    x=bounded_sample(seed) if exact else sample(10,seed)
    modulus=None if exact else P
    w=np.zeros((10,4,4+len(chosen)),dtype=object if exact else np.int64)
    lookup=[[moved_edge(e) for e in graph] for graph in chosen]
    for pair in combinations(range(10),2):
        J=[j for j in range(10) if j not in pair]
        h=x[list(pair)].sum(axis=0)
        merged=np.vstack((x[J],h))
        dets=signed_dets(merged,modulus)
        values=np.r_[symbols(merged,True,modulus),[sym_value(dets,ed,modulus) for ed in lookup]]
        w[list(pair)]+=h[:,None]*values[None,:]
    d=ward_rows(x,w,modulus)
    mixed=attach(x,True,True,modulus)
    aug=np.column_stack((d,mixed))
    print("flag",seed,"ranks",len(echelon(d)[1]),len(echelon(aug)[1]),flush=True)
    return aug


def solve_exact(matrix):
    width = matrix.shape[1]-1
    _, pivots = echelon(np.asarray(matrix[:,:-1].T % P, dtype=np.int64))
    assert len(pivots) == width
    rows = [[Fraction(int(z)) for z in matrix[i]] for i in pivots]
    for col in range(width):
        j = next(j for j in range(col,width) if rows[j][col])
        rows[col], rows[j] = rows[j], rows[col]
        factor = rows[col][col]
        rows[col] = [z/factor for z in rows[col]]
        for j,row in enumerate(rows):
            if j != col:
                factor = row[col]
                rows[j] = [z-factor*y for z,y in zip(row,rows[col])]
    result=[r[-1] for r in rows]
    assert all(sum(int(x)*a for x,a in zip(row[:-1],result)) == int(row[-1]) for row in matrix)
    return result


if __name__=="__main__":
    start=perf_counter()
    sets=discover() if "--discover" in sys.argv else FROZEN
    exact = "--exact" in sys.argv
    combined=np.vstack([measure(s,sets,exact) for s in (734,12317)])
    if exact:
        print("exact common upper:", [str(x) for x in solve_exact(combined)],flush=True)
    else:
        R,piv=echelon(combined)
        assert piv == list(range(10))
        print("common modular upper",R[:,-1].tolist(),flush=True)
    print("elapsed seconds",round(perf_counter()-start,3),flush=True)

