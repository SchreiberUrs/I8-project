"""Independent odd-characteristic Koszul ranks for a rational Artinian section.

Rank over the residue field is used only as a lower bound over Q. After checking
flat graded dimensions and bidegrees, integral Euler characteristics recover the
full rational free BV ghost/antifield multiplicities.
"""
from itertools import combinations
from math import comb
import json
from A0016_finite_model import H, VARS, frame, monomials, quadrics


ZERO = (0,0)


def add(x,y):
    a,b=x
    c,d=y
    return ((a&~(c|d)) | (c&~(a|b)) | (b&d),
            (b&~(c|d)) | (d&~(a|b)) | (a&c))


def neg(x):
    return x[1],x[0]


def impose(rows,v):
    a,b=v
    while a|b:
        k=(a|b).bit_length()-1
        if k not in rows:
            rows[k] = (a,b) if a>>k else (b,a)
            return
        u=rows[k]
        a,b=add((a,b),neg(u) if a>>k else u)


def image(v,values):
    result=ZERO
    for sign,bits in enumerate(v):
        while bits:
            low=bits&-bits
            pair=values[low.bit_length()-1]
            result=add(result,neg(pair) if sign else pair)
            bits^=low
    return result


def quotient(seed):
    q=[[(k,x%3) for k,x in row.items() if x%3] for row in quadrics(frame(seed))]
    basis=[[0]]
    nf=[{0:(1,0)}]
    for d in range(1,9):
        forms={}
        candidates=[]
        old={m:i for i,m in enumerate(basis[-1])}
        for m in monomials(d):
            for var in VARS:
                if (m//var)%16==0 or m-var in old:
                    continue
                pulled=ZERO
                for s,bits in enumerate(nf[-1][m-var]):
                    while bits:
                        low=bits&-bits
                        term=forms[basis[-1][low.bit_length()-1]+var]
                        pulled=add(pulled,neg(term) if s else term)
                        bits^=low
                forms[m]=pulled
                break
            else:
                forms[m]=(1<<len(candidates),0)
                candidates.append(m)
        rows={}
        if d>=2:
            for m in monomials(d-2):
                for quad in q:
                    v=ZERO
                    for k,x in quad:
                        term=forms[m+k]
                        v=add(v,term if x==1 else neg(term))
                    impose(rows,v)
        images,standard=[],[]
        for i,k in enumerate(candidates):
            if i in rows:
                pos,minus=rows[i]
                images.append(neg(image((pos^(1<<i),minus),images)))
            else:
                images.append((1<<len(standard),0))
                standard.append(k)
        basis.append(standard)
        nf.append({k:image(v,images) for k,v in forms.items()})
    return basis,nf


def ranks(basis,nf):
    masks=[[sum(1<<i for i in t) for t in combinations(range(9),j)] for j in range(10)]
    result={}
    for p in range(7):
        for j in range(1,10):
            row_index={v:i*len(basis[p+1]) for i,v in enumerate(masks[j-1])}
            pivots={}
            for t in masks[j]:
                terms=[(VARS[i],row_index[t^(1<<i)]) for i in range(9) if (t>>i)&1]
                for monomial in basis[p]:
                    pos,minus=0,0
                    for sign,(var,offset) in enumerate(terms):
                        a,b=nf[p+1][monomial+var]
                        if sign%2:
                            a,b=b,a
                        pos |= a<<offset
                        minus |= b<<offset
                    impose(pivots,(pos,minus))
            result[p,j]=len(pivots)
    return result


def main(seed):
    basis,nf=quotient(seed)
    dims=list(map(len,basis))
    if tuple(dims)!=H+(0,):
        return dict(seed=seed,field=3,graded_dimensions=dims,regular_section_mod_three=False)
    rk=ranks(basis,nf)
    cohom=[]
    for p in range(8):
        for j in range(10):
            d=H[p]*comb(9,j)-rk.get((p,j),0)-rk.get((p-1,j+1),0)
            assert d>=0
            if d: cohom.append([p,j,d])
    totals=[p+j for p,j,d in cohom]
    unique=len(totals)==len(set(totals))
    if unique:
        for p,j,d in cohom:
            chi=sum((-1)**a*H[p+j-a]*comb(9,a) for a in range(10) if 0<=p+j-a<8)
            assert chi==(-1)**j*d
    return dict(seed=seed,field=3,graded_dimensions=dims,regular_section_mod_three=True,
                rational_bidegrees_forced_by_Euler=unique,
                cohomology_dimensions_as_rational_upper_bounds=cohom,
                by_lambda_degree=[sum(d for q,j,d in cohom if q==p) for p in range(8)],
                modular_differential_ranks={f"{p},{j}":v for (p,j),v in rk.items()})


if __name__=="__main__":
    import sys
    print(json.dumps(main(int(sys.argv[1]) if len(sys.argv)>1 else 3),indent=2))
