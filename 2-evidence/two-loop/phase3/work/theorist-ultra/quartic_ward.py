"""Direct quartic-action contribution to the four-wave source Ward identity."""
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
import source_corner as s
import crossed_corner as c
import source_permutations as perm

EXPECTED="d050c849404b4271228fe3f9dadd84260786fab52ddcd48303b1f5db08a4b4a1"
p,k,r,X,t,m=perm.p,perm.k,perm.r,perm.X,perm.t,perm.m


def shear(first,second,form):
    terms=[]
    for weight,H in form:
        for i,w in enumerate(H):
            if c.dot(w,second):
                terms.append((-weight,H[:i]+(first,)+H[i+1:]))
    return terms


def current(form):
    return [s.add(*[(coeff,c.T(v,H)) for coeff,H in form]) for v in range(11)]


def plus(*pairs):
    return tuple(map(sum,zip(*pairs)))


def varied_pauli(a,b,H,B):
    # All covectors in the cubic Pauli action are transformed by the inverse frame.
    # t and B carry one coordinate vector-spinor covector each.
    assert not c.dot(a,b) and not c.dot(t,b)
    dH=shear(a,b,H)
    dB=[s.add((-c.dot(a,v),B[b])) for v in range(11)]
    return perm.rank_parts(dH,B),perm.rank_parts(H,dB)


def main():
    assert sha256((Path(__file__).resolve().parent/"source_permutations.py").read_bytes()).hexdigest()==EXPECTED
    # The linear SUSY variation of the coframe on this gravitino is zero.
    assert all(not c.gamma(v,c.xi).get(m,0) for v in range(11))
    # The analogous 3-form output also vanishes on this polarization.
    assert all(not c.blade((a,b),c.xi).get(m,0) for a in range(11) for b in range(a))
    for symmetric in (False,True):
        total=0
        for first,second in ((perm.F1,perm.F2),(perm.F2,perm.F1)):
            H=second
            B=current(first)
            source=perm.rank_parts(second,perm.varied_form(first,symmetric))
            dF,dB=varied_pauli(p,X,H,B)
            if symmetric:
                revF,revB=varied_pauli(X,p,H,B)
                dF=tuple(Q(x+y,2) for x,y in zip(dF,revF))
                dB=tuple(Q(x+y,2) for x,y in zip(dB,revB))
            print("sym",symmetric,"source",source,"quartic/F",dF,"quartic/psi",dB)
            total+=sum(plus(source,dF,dB))
        print("complete four-wave sum",total)
        assert total==0


if __name__=="__main__":
    main()
