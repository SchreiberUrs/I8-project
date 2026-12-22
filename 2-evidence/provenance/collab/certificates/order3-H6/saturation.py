"""A block-triangular independence certificate for the 419 + 11 tensors.
Use nine actual plane evaluations and two strict evaluations; no identification
of the full section space, or relation between a plane and a strict coordinate, is needed.
"""
from collections import Counter
from itertools import combinations, permutations, product
from math import factorial, prod
from pathlib import Path
import json
import sys
import numpy as np
from flint import fmpq_mat as Q, fmpz_mat as Z, nmod_mat
from anatomy import mod, piv

from global_bound import NINE, D2, D4, AUDIT, HERE, payload, read

EDGES=list(combinations(range(9),4))

def table(z,n):
    return [list(map(int,r.split())) for r in payload(z,n).decode().splitlines() if r.strip()]

def cubic_polynomial(word):
    """Two cycles of three rank-one endomorphisms; values in the symmetric bracket basis."""
    triples=[(2*i,2*i+1,word[i]) for i in range(3)]
    singles=[(6+i,*word[3+3*i:6+3*i]) for i in range(3)]
    terms=Counter()
    for cycle in ((1,2,0),(2,0,1)):
        for bits in product(range(2),repeat=3):
            edges=singles+[(*triples[i],2*cycle[i]+bits[i]) for i in range(3)]
            if any(len(set(e))<4 for e in edges):continue
            inv=sum(x>y for e in edges for i,x in enumerate(e) for y in e[i+1:])
            mon=tuple(sorted(EDGES.index(tuple(sorted(e))) for e in edges))
            terms[mon]+=(-1)**(sum(bits)+inv)
    return terms

def symmetrize(h, monomials):
    assert len(h)==9 and not any(map(sum,zip(*h)))
    keys=list(dict.fromkeys(tuple(v) for v in h))
    ids=tuple(keys.index(tuple(v)) for v in h)
    perms=np.array(sorted(set(permutations(ids))),dtype=np.intp)
    n=len(keys)
    d=np.zeros((n,)*4,dtype=np.int64)
    for ix in combinations(range(n),4):
        value=int(Z([list(keys[i]) for i in ix]).det())
        for perm in permutations(ix):
            inv=sum(a>b for i,a in enumerate(perm) for b in perm[i+1:])
            d[perm]=(-1)**inv*value
    mult=prod(factorial(c) for c in Counter(ids).values())
    assert int(abs(d).max())**6*factorial(9)<2**63
    needed={e for mon in monomials for e in mon}
    brackets={e:d[tuple(perms[:,k] for k in EDGES[e])] for e in needed}
    return {t:mult*int(np.prod([brackets[k] for k in t],axis=0).sum()) for t in monomials}

def run():
    z=NINE/"nine-leg-reference-audit.zip"
    seeds=table(z,"project/night-rank4/positive-seeds.txt")
    idx=table(z,"project/night-rank4/positive-A.txt")[1]
    basis=[tuple(seeds[i]) for i in idx]
    desc=read(D4,"d4-inputs/true-global-contact-basis.json")
    cubic=[cubic_polynomial(w) for w in desc['scalar_basis']]
    mons=set(basis)
    for poly in cubic:mons.update(poly)
    orig=json.loads((NINE/"rank4-scalar-fixtures.json").read_bytes())
    u0=Z([[sym[t] for t in basis] for h in orig["labels"] for sym in [symmetrize(h,basis)]])
    assert u0==Z(orig["values"]) and u0.det()
    tar=json.loads((HERE/"plane-fixtures.json").read_bytes())
    target=[]; raw_cubic=[]
    for counts,vectors,_ in tar:
        h=[v for n,v in zip(counts,vectors) for _ in range(n)]
        sym=symmetrize(h,mons)
        target.append([sym[t] for t in basis])
        raw_cubic.append([sum(c*sym[t] for t,c in poly.items()) for poly in cubic])
    plane_separator=Z(target+[orig["values"][0]]).det()
    assert plane_separator
    src=table(AUDIT,"rank4-input/full-exact-rank4-seeds.txt")
    tab=table(AUDIT,"rank4-input/full-exact-rank4-values.txt")
    i=next(i for i in range(len(src)) if src[i:i+9]==desc['scalar_basis'])
    s=Z([row[i:i+9] for row in tab])
    cubic_matrix=Z(raw_cubic)
    assert s.det() and cubic_matrix.det()
    ratio=next(Q([[b]])[0,0]/a for a,b in zip(cubic_matrix.entries(),s.entries()) if a)
    assert Q(s)==Q(cubic_matrix)*ratio
    for col in desc["columns"]:
        g=col['id']+9*(col['id']>=i)
        assert src[g]==col['word']
        d,n=col['subtract']
        for row in tab:assert d*row[g]==sum(v*c for v,c in zip(row[i:i+9],n))
        nv=2*(len(src[g])-12)
        assert all(src[g].count(label)>=(2 if label<nv else 1) for label in range(9))
    assert len(desc['columns'])==419
    section=read(D2,"d2-section-columns.json")
    scale=Z(10,11)
    for j in range(10):scale[j,j]=int(section['row_divisors'][j])
    scalar=Q(Z(target))*Q(u0).solve(Q(scale))
    strict=Q(section['strict_response'])
    eleven=Q(scalar.tolist()+strict.tolist())
    determinant=eleven.det()
    assert determinant
    ratio_mod=int(determinant.numerator)%1009*pow(int(determinant.denominator)%1009,-1,1009)%1009
    # A second, strict-free minor: ten measured binary combinations annihilate
    # the relative columns by raw multiplication. Add one actual plane evaluation.
    sep=HERE.parent/"order3-centered-separation"/"order3-centered-separation.zip"
    ell=Z([r["coeff"] for r in read(sep,"morning-affine-tests.json.gz")["rows"]])
    B=Z(read(sep,"morning-fixed-matrix.json.gz")["n"])
    assert ell*B==Z(42,419)
    projected=Q(section["primitive_constraint_columns"])
    assert projected.rank()==10
    n,_=projected.numer_denom()
    bb=piv(mod(n.transpose()))
    if len(bb)!=10:
        # Use exact rational RREF if the stored denominators specialize poorly.
        rr,rank=projected.transpose().rref()
        bb=[next(j for j in range(42) if rr[i,j]) for i in range(rank)]
    tests=[projected.tolist()[i] for i in bb]
    pi=next(i for i in range(9) if Q(tests+[scalar.tolist()[i]]).det())
    mixed=Q(tests+[scalar.tolist()[pi]])
    proofdet=mixed.det()
    # Use only raw parent and plane readings. anatomy verifies the exact kernel
    # equations for Y. It reduces E*(FK)^(-1) times the actual parent observations
    # modulo 1009, a unit prime for each denominator and both change-of-frame minors.
    observation=json.loads((HERE/"anatomy.json").read_bytes())
    parent_rows=observation["raw_parent_observations_mod1009"]
    assert len(parent_rows)==10
    def residue(v):
        return int(v.numerator)%1009*pow(int(v.denominator)%1009,-1,1009)%1009
    pure=nmod_mat(parent_rows+[[residue(v) for v in scalar.tolist()[pi]]],1009)
    pure_det=int(pure.det())
    assert pure_det==403
    return dict(plane9=target,full_plane_separating_determinant=str(plane_separator),reference10=orig['values'],cubic_units=str(ratio),
                exact_relative_plane_zeros=9*419,strict_positive_volume_zeros=2*419,
                lower_right_11=[[str(v) for v in row] for row in eleven.tolist()],
                determinant=str(determinant),determinant_mod1009=ratio_mod,
                strict_rank=strict.rank(),basis_size=430, pure_parent_plane_minor_mod1009=pure_det,
                pure_parent_quotient_indices=observation["raw_parent_quotient_indices"],
                strict_free_binary_rows=bb, strict_free_plane_row=pi,
                strict_free_minor=[[str(t) for t in row] for row in mixed.tolist()],
                strict_free_determinant=str(proofdet),
                strict_free_minor_mod1009=int(proofdet.numerator)%1009*pow(int(proofdet.denominator)%1009,-1,1009)%1009)

if __name__=="__main__":
    result=run()
    path=HERE/"saturation.json"
    if "--write" in sys.argv:path.write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")
    else:assert json.loads(path.read_bytes())==result
    print("430-column block certificate; 11-block determinant mod 1009 =",result["determinant_mod1009"])

