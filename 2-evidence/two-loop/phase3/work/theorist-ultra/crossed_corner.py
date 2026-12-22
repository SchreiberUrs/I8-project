"""Contract the two bare CJS central vertices in eleven complex dimensions."""
from fractions import Fraction as Q
from functools import lru_cache
from hashlib import sha256
from itertools import combinations, permutations
from pathlib import Path
import source_corner as src

HERE = Path(__file__).resolve().parent
EXPECTED = "41c3045382d6778c5ee896818392cb99b54401a7aa9fd0e85a30df3911a6bd17"
p, k, X, r = 0, 1, 6, 2
F = (k,7,8,9)
xi = {24: 1}


def dual(i):
    return (i+5)%10 if i<10 else 10


def dot(i,j):
    return int(dual(i)==j)


def gamma(i, spin):
    return src.gamma(i,spin) if i<10 else {m: (-1)**m.bit_count()*c for m,c in spin.items()}


def blade(indices, spin):
    return src.add(*[(c,dict(single(tuple(indices),m))) for m,c in spin.items()])


@lru_cache(maxsize=None)
def single(indices, mask):
    if len(indices) != len(set(indices)):
        return ()
    if not indices:
        return ((mask,1),)
    i,tail = indices[0],indices[1:]
    terms = [(1,gamma(i,dict(single(tail,mask))))]
    for j,kleg in enumerate(tail):
        if dot(i,kleg):
            terms.append((-(-1)**j,dict(single(tail[:j]+tail[j+1:],mask))))
    return tuple(src.add(*terms).items())


def T(v,form):
    interior=[((-1)**i,blade(form[:i]+form[i+1:],xi)) for i,w in enumerate(form) if dot(v,w)]
    return src.add((Q(1,12),blade((v,)+form,xi)),(-Q(1,6),src.add(*interior)))


def varied(first,second,v):
    terms = [(dot(first,v), T(second,F))]
    for j,w in enumerate(F):
        if dot(w,second):
            terms.append((-1,T(v,F[:j]+(first,)+F[j+1:])))
    return src.add(*terms)


def source(sym):
    if sym:
        return [src.add((Q(1,2),varied(p,X,i)),(Q(1,2),varied(X,p,i))) for i in range(11)]
    return [varied(p,X,i) for i in range(11)]


def pauli(t,H,B):
    six=src.add(*[(24,blade((t,)+H+(j,),B[dual(j)])) for j in range(11)])
    terms=[]
    for perm in permutations(range(4)):
        i,j,k0,l=perm
        if dot(t,H[i]):
            sign=(-1)**sum(a>b for h,a in enumerate(perm) for b in perm[h+1:])
            terms.append((12*sign,blade((H[j],H[k0]),B[H[l]])))
    return six,src.add(*terms)


def pair_current(t,A,B):
    # The outgoing three-form momentum is -e1-e2-e3.
    ch=[pauli(t,(j,)+A,B) for j in (0,1,2)]
    return tuple(src.add(*[(-1,x[h]) for x in ch]) for h in (0,1))


def admissible_mask(t,m):
    # Dual spinor d_m annihilates gamma(r) and gamma(t).
    return not (m & (1<<r)) and bool(m & (1<<(t%5))) == (t>=5)


def main():
    assert sha256((HERE/"source_corner.py").read_bytes()).hexdigest() == EXPECTED
    for indices in ((0,5),(0,6,5),(2,0,7,8,9),(1,0,6,7,9)):
        for m in range(32):
            assert blade(indices,{m:1}) == src.antisym(indices,{m:1})
    for sym in (False,True):
        B=source(sym)
        assert src.row(B[2]) == (Q(1,2) if sym else 1)
        found=0
        for t in (0,1,3,4,5,6,8,9):
            for A in combinations((0,1,2,3,4,8,9,10),3):
                six,two=pair_current(t,A,B)
                for m,c in src.add((1,six),(1,two)).items():
                    if admissible_mask(t,m):
                        print("sym",sym,"t,A,mask",t,A,m,"six,two,total",
                              six.get(m,0),two.get(m,0),c)
                        found+=1
                        break
                if found:
                    break
            if found:
                break
        assert found


if __name__=="__main__":
    main()
