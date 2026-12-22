"""Minimal 11d spinor: linearized translation bracket and a second-order tangent obstruction."""
from pathlib import Path
from fractions import Fraction as F
from itertools import product
import json

HERE = Path(__file__).resolve().parent
TOP = 31
def unit(mask):
    return {mask: 1}

def sign(p):
    return -1 if p % 2 else 1

def wedge(a, b):
    p, q = a, b
    if p & q:
        return 0
    return sign(sum((q & ((1 << i)-1)).bit_count() for i in range(5) if p & (1 << i)))

def pairing(s, t):
    return sum(x*y*sign(m.bit_count()*(m.bit_count()+1)//2)*wedge(m,n)
               for m,x in s.items() for n,y in t.items() if (m^n)==TOP)

def gamma(v, s):
    if v==10:
        return {m:sign(m.bit_count())*x for m,x in s.items()}
    b=1<<(v%5)
    return {m^b:sign((m & (b-1)).bit_count())*x for m,x in s.items() if bool(m&b)==(v<5)}

def bilinear(s, t):
    return [pairing(s, gamma(v,t)) for v in range(11)]

def rank(rows):
    a=[list(map(F,row)) for row in rows]
    i=0
    for j in range(len(a[0])):
        ii=next((k for k in range(i,len(a)) if a[k][j]),None)
        if ii is None:continue
        a[i],a[ii]=a[ii],a[i]
        for k in range(i+1,len(a)):
            f=a[k][j]/a[i][j]
            a[k]=[x-f*y for x,y in zip(a[k],a[i])]
        i+=1
    return i

def main():
    assert not any((p/"STOP").exists() for p in [HERE.parent,HERE.parent.parent])
    spinors=[unit(m) for m in range(32)]
    q=unit(0)
    assert not any(bilinear(q,q))
    checks=0
    for i,j in product(range(11),repeat=2):
        expected=2 if i==j==10 else int(i<10 and j<10 and abs(i-j)==5)
        for m,s in enumerate(spinors):
            x,y=gamma(i,gamma(j,s)),gamma(j,gamma(i,s))
            assert all(x.get(n,0)+y.get(n,0)==expected*int(n==m) for n in set(x)|set(y)|{m})
            checks+=1
    for s,t in product(spinors,repeat=2):
        assert pairing(s,t)==-pairing(t,s) and bilinear(s,t)==bilinear(t,s)
    # Covector rows in order contractions, wedge generators, parity.
    cols=[bilinear(q,s) for s in spinors]
    assert rank(cols)==6
    assert not any(x for c in cols for x in c[:5])
    eta={0b00111:1,0b11001:1}
    simple=unit(0b00111)
    obstruction=bilinear(eta,eta)
    assert not any(bilinear(q,eta)) and obstruction==[2]+[0]*10 and rank(cols+[obstruction])==7
    assert not any(bilinear(q,simple)+bilinear(simple,simple))
    data=dict(clifford_basis_checks=checks,spinor_pairs_checked=32*32,rank_of_translation_linearization=rank(cols),
              tangent_dimension=32-rank(cols),nonzero_degree_masks=[i for i,c in enumerate(cols) if any(c)],
              eta_masks=list(eta),second_order_covector=obstruction,augmented_rank=rank(cols+[obstruction]),
              decomposable_tangent_extends=True)
    if any((p/"STOP").exists() for p in [HERE.parent,HERE.parent.parent]):return
    (HERE/"spinor-cone.json").write_text(json.dumps(data,indent=2)+"\n",encoding="ascii")
    print(json.dumps(data))
if __name__=="__main__":main()
