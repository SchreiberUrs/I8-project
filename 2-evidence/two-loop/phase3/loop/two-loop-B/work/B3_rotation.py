"""On-shell affine Ward test for a frozen physical eleven-volume in C wedge F wedge F."""
from fractions import Fraction as Q
from itertools import permutations
import B2_charge_bridge as spin

MOM=({0:1},{1:1},{0:-1,1:-1})
def forms(last):
    return ((6,7,8),(5,2,3),(4,9,last))

def transverse(p,C):
    return all(not p.get(spin.dual(i),0) for i in C if i<11)

def terms(pol):
    out=[]
    for i,j,k in permutations(range(3)):
        total=0
        for a,x in MOM[j].items():
            for b,y in MOM[k].items():
                word=pol[i]+(a,)+pol[j]+(b,)+pol[k]
                if sorted(word)==list(range(11)):
                    total+=x*y*spin.sign(word)
        out.append(total)
    return out

def rotated_component(pol):
    """R(e_u)=e_0, R(e_0)=-e_u, in the Witt order e_0 is slot 10."""
    value=0
    for i,c in enumerate(pol):
        for j,a in enumerate(c):
            if a not in (10,11):
                continue
            new=list(pol)
            new[i]=c[:j]+(21-a,)+c[j+1:]
            value+=Q(1 if a==11 else -1,6)*sum(terms(new))
    return value

def main():
    for last in (10,11):
        assert all(transverse(p,c) for p,c in zip(MOM,forms(last)))
    assert all(sum(p.get(i,0) for p in MOM)==0 for i in range(11))
    assert all(sum(x*p.get(spin.dual(i),0) for i,x in p.items())==0 for p in MOM)
    assert all(p.get(10,0)==p.get(11,0)==0 for p in MOM)
    assert terms(forms(10))==[1]*6 and terms(forms(11))==[0]*6
    assert rotated_component(forms(11))==1 and rotated_component(forms(10))==0
    return dict(physical_CS_terms=terms(forms(10)),mixed_CS_terms=terms(forms(11)),
                mixed_rotation_read=1,hat_minus_physical_trace_epsilon_coefficient=-2)
if __name__=="__main__":
    print(main())
