"""Exact interpolation test of the four-direction extremal Ward equation."""
from functools import cache
from itertools import combinations, permutations, product
from math import factorial
from time import perf_counter
from hashlib import sha256
from rank_four_basis import bounded_sample, label_permutations, measure, FROZEN, solve_exact
from rank_four_symbols import np, P, determinants, fours, partitions, ward_rows


def character_dimension(lam, types):
    rho=(3,2,1,0)
    size=max(lam)+4
    current=np.zeros((size,)*4,dtype=np.int64)
    current[(0,)*4]=1
    excess=sum(lam)-sum(n*minimum for n,minimum in types)
    for number,minimum in types:
        states=np.zeros((number+1,)+(size,)*4,dtype=np.int64)
        states[0]=current
        for w in product(range(size),repeat=4):
            if not minimum<=sum(w)<=minimum+excess:
                continue
            src=tuple(slice(0,size-v) for v in w)
            dst=tuple(slice(v,size) for v in w)
            for n in range(1,number+1):
                states[(n,)+dst]+=states[(n-1,)+src]
        current=states[number]
    terms=[]
    for k in range(5):
        total=0
        for perm in permutations(rho):
            sign=(-1)**sum(perm[i]<perm[j] for i,j in combinations(range(4),2))
            for ext in combinations(range(4),k):
                wt=tuple(lam[i]+rho[i]-perm[i]-(i in ext) for i in range(4))
                if min(wt)>=0:
                    total+=sign*int(current[wt])
        terms.append(total)
    return terms, sum((-1)**i*x for i,x in enumerate(terms))


@cache
def move_tables():
    table=np.zeros((10,)*4,dtype=np.int16)
    for i,idx in enumerate(fours(10),1):
        for perm in permutations(range(4)):
            sign=(-1)**sum(perm[a]>perm[b] for a,b in combinations(range(4),2))
            table[tuple(idx[list(perm)])]=sign*i
    perm=np.column_stack((np.zeros(len(label_permutations()),dtype=np.uint8),label_permutations()+1))
    return table,perm


@cache
def moved(e):
    table,perm=move_tables()
    return table[tuple(perm[:,k] for k in e)]


def generate_graph(rng):
    allparts=tuple(partitions(5))
    while True:
        part=allparts[int(rng.integers(len(allparts)))]
        degrees=[2+y for y in part]+[2]*(10-len(part))
        options=sorted({(a,b) for i,a in enumerate(degrees) for j,b in enumerate(degrees)
                        if i!=j and a<=6 and (max(degrees)<7 or b==7)})
        d0,d1=options[int(rng.integers(len(options)))]
        degrees.remove(d0)
        degrees.remove(d1)
        degrees=[d0,d1-1]+degrees  # vertex 1 supplies one free vector index.
        tokens=np.repeat(np.arange(10),degrees)
        for _ in range(65):
            rng.shuffle(tokens)
            edges=tuple(sorted(tuple(sorted(map(int,row))) for row in tokens.reshape(6,4)))
            if any(len(set(row))<4 for row in edges):
                continue
            profiles=[tuple(i for i,e in enumerate(edges) if j in e) for j in range(2,10)]
            if any(len(x)%2 and profiles.count(x)>1 for x in profiles):
                continue
            return edges


FLAGS=(734,12317,50813,89204)
LAMBDA=(-150,-54,-63,-15,-30,28,-124,16,56,56)  # common denominator 252


def data():
    all_data=[]
    for seed in FLAGS:
        x=bounded_sample(seed)
        marked=[]
        for i in range(10):
            order=[i]+[j for j in range(10) if j!=i]
            points=x[order]
            dets=determinants(points)
            marked.append((np.r_[0,dets,-dets[::-1]],points[1:]))
        all_data.append((x,marked))
    return all_data


def test_vector(graph,all_data):
    # All residues have size <=1008, hence a product of six fits in a signed int64.
    assert (P-1)**6<2**63
    edges=[moved(e) for e in graph]
    values=[]
    for x,marked in all_data:
        w=[]
        for dets,points in marked:
            term=dets[edges[0]]*dets[edges[1]]
            for e in edges[2:]:
                term*=dets[e]
            weights=(term%P).reshape(9,factorial(8)).sum(axis=1)%P
            w.append(weights@points)
        values.extend(ward_rows(x,np.asarray(w)[:,:,None])[:,0])
    return np.asarray(values,dtype=np.int64)%P


def span(max_attempts=240):
    rng=np.random.default_rng(551029)
    all_data=data()
    basis=[]
    retained=[]
    det=1
    for trial in range(1,max_attempts+1):
        g=generate_graph(rng)
        row=test_vector(g,all_data)
        for pivot,v in basis:
            row=(row-row[pivot]*v)%P
        nz=np.flatnonzero(row)
        if not len(nz):
            continue
        pivot=int(nz[0])
        det=det*int(row[pivot])%P
        basis.append((pivot,row*pow(int(row[pivot]),-1,P)%P))
        retained.append((trial,pivot,g))
        if len(basis)%10==0 or len(basis)==51:
            print("trial",trial,"rank",len(basis),"pivot determinant",det,flush=True)
        if len(basis)==51:
            print("accepted trial and row pairs",[(i,j) for i,j,g in retained],flush=True)
            digest=sha256(repr(retained).encode("ascii")).hexdigest()
            assert det==192 and trial==88
            assert digest=="7c2c4f69621230c8cd6717947130ce4260cd408dc849fbb56b3b87dfa4639642"
            print("retained SHA-256",digest,flush=True)
            return
    raise RuntimeError(f"obtained rank {len(basis)} with the allotted trials")


if __name__=="__main__":
    start=perf_counter()
    checks=[((7,6,6,6),[(9,2),(1,2)],86),((7,6,6,6),[(10,2)],12),
            ((6,6,6,6),[(9,2),(1,1)],23)]
    for lam,types,wanted in checks:
        terms,n=character_dimension(lam,types)
        assert n==wanted
        print("character",lam,types,terms,n,flush=True)
    span()
    for flag in FLAGS:
        matrix=measure(flag,FROZEN,exact=True)
        for row in matrix:
            assert sum(int(x)*a for x,a in zip(row[:-1],LAMBDA))==252*int(row[-1])
    print("exact Ward identity on all interpolating rows; seconds",round(perf_counter()-start,3),flush=True)
