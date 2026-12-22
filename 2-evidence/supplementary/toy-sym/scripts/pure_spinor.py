"""Exact Fock-space certificate of the pure-spinor six-form zero.
Clifford metric: {w_i,c_j}=delta_ij; 10 vector axes are 5 wedges + 5 contractions.
All entries are integers. r is Grassmann-odd in the tangent to the pure-spinor cone.
"""
from itertools import combinations, permutations
from fractions import Fraction as Q
from pathlib import Path
import json

def signperm(xs): return (-1)**sum(xs[i]>xs[j] for i in range(len(xs)) for j in range(i+1,len(xs)))
def gamma(axis,mask):
    i=axis%5; bit=1<<i; sign=(-1)**((mask&(bit-1)).bit_count())
    if axis<5: return None if mask&bit else (mask|bit,sign)
    return (mask^bit,sign) if mask&bit else None

def act(axes,mask):
    val=1
    for axis in reversed(axes):
        pair=gamma(axis,mask)
        if pair is None: return (0,0)
        mask,s=pair; val*=s
    return mask,val

def bilinear(axes,mask):
    # <vacuum,Gamma_[axes] r> is the top-form coefficient.
    return sum(Q(signperm(p)*act(p,mask)[1],6) for p in permutations(axes) if act(p,mask)[0]==31)

def main():
    # Purity linearization B(vac,gamma_a r)=0 removes degree-four spinors.
    even=[m for m in range(32) if m.bit_count()%2==0]
    tangent=[m for m in even if all(act((a,),m)[0]!=31 or act((a,),m)[1]==0 for a in range(10))]
    assert tangent==[m for m in even if m.bit_count() in (0,2)] and len(tangent)==11
    for m in range(32):
        for a in range(10):
            for b in range(10):
                terms={}
                for aa,bb in [(a,b),(b,a)]:
                    mm,c=act((aa,bb),m); terms[mm]=terms.get(mm,0)+c
                terms={mm:c for mm,c in terms.items() if c}
                expected={m:1} if a%5==b%5 and (a<5)!=(b<5) else {}
                assert terms==expected
    omega={abc:{m:bilinear(abc,m) for m in tangent if bilinear(abc,m)} for abc in combinations(range(10),3)}
    support={abc:v for abc,v in omega.items() if v}
    assert len(support)==10 and all(max(abc)<5 for abc in support)
    # Explicit coefficient checks for each six-form and each odd r pair.
    count=0
    for six in combinations(range(10),6):
        for r,s in combinations(tangent,2):
            v=0
            for left in combinations(six,3):
                right=tuple(a for a in six if a not in left)
                v+=signperm(left+right)*(omega[left].get(r,0)*omega[right].get(s,0)-omega[left].get(s,0)*omega[right].get(r,0))
            assert v==0
            count+=1
    out={'clifford_checks':32*100,'tangent_dimension':len(tangent),'threeform_support':{str(k):{str(m):str(v) for m,v in d.items()} for k,d in support.items()},'sixform_coefficients_zero':count,'scope':'canonical nonzero pure spinor; covariance extends to entire pure-spinor cone; imports the BV bracket-to-sixform reduction of Cederwall-Karlsson eq 5.6'}
    (Path(__file__).resolve().parents[1]/'results/pure_spinor.json').write_text(json.dumps(out,indent=2)+'\n')
    print('Pure-spinor check:',count,'exact six-form zeros; 3200 Clifford relations; tangent dimension 11')
if __name__=='__main__': main()
