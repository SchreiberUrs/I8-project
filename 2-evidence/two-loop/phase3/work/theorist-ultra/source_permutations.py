"""Ordered source assignments and independent 6-gamma check at a four-wave fixture."""
from fractions import Fraction as Q
from itertools import permutations
from math import factorial
from hashlib import sha256
from pathlib import Path
import crossed_corner as c
import source_corner as s

HERE=Path(__file__).resolve().parent
EXPECTED="eea0a2924afc18a7a2e7d24f7dabe609c7613bcfb3ef97ba94af9afd3492252c"
p,k,r,X,t,m=0,1,2,6,3,19
F1=[(1,(k,7,8,9))]
F2=[(-1,(i,1,4,8)) for i in (p,k,r) if i!=1]


def varied_flux(first,second,v,H):
    terms=[(c.dot(first,v),c.T(second,H))]
    for j,w in enumerate(H):
        if c.dot(w,second):
            terms.append((-1,c.T(v,H[:j]+(first,)+H[j+1:])))
    return s.add(*terms)


def varied_form(form,sym):
    B=[]
    for v in range(11):
        terms=[]
        for coef,H in form:
            if sym:
                terms.extend([(Q(coef,2),varied_flux(p,X,v,H)),(Q(coef,2),varied_flux(X,p,v,H))])
            else:
                terms.append((coef,varied_flux(p,X,v,H)))
        B.append(s.add(*terms))
    return B


def rank_parts(form,B):
    parts=[(coef,c.pauli(t,H,B)) for coef,H in form]
    return tuple(sum(coef*part[i].get(m,0) for coef,part in parts) for i in (0,1))


def sign(perm):
    return (-1)**sum(x>y for i,x in enumerate(perm) for y in perm[i+1:])


def direct_blade(word,spin):
    if len(set(word))<len(word):
        return {}
    terms=[]
    for q in permutations(range(len(word))):
        z=spin
        for j in reversed(q):
            z=c.gamma(word[j],z)
        terms.append((Q(sign(q),factorial(len(q))),z))
    return s.add(*terms)


def direct(form,B):
    six=two=0
    for coeff,H in form:
        for j in range(11):
            six+=24*coeff*direct_blade((t,)+H+(j,),B[c.dual(j)]).get(m,0)
        for order in permutations(range(4)):
            a,b,d,e=[H[j] for j in order]
            if c.dot(t,a):
                two+=12*coeff*sign(order)*direct_blade((b,d),B[e]).get(m,0)
    return six,two


def main():
    assert sha256((HERE/"crossed_corner.py").read_bytes()).hexdigest()==EXPECTED
    for i in range(32):
        for j in (r,t):
            assert c.gamma(j,{i:1}).get(m,0)==0
    for first,second in ((F1,F2),(F2,F1)):
        assert all(len(set(H+G))<8 for _,H in first for _,G in second)
    for sym in (False,True):
        parts=[]
        for first,second in ((F1,F2),(F2,F1)):
            B=varied_form(first,sym)
            val=rank_parts(second,B)
            assert val==direct(second,B)
            parts.append(val)
        print("symmetric frame",sym,"(six,two) ordered C1,C2",parts,"sum",sum(map(sum,parts)))


if __name__=="__main__":
    main()
