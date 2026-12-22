"""One rational determinant-one center and exact charged-pole regularity for every product on the harmonic tuple."""
from fixed_harmonic_planes import H,PAT
from clebsch_principal_pencil import RHO,H as TARGET
from clebsch_jet_probe import hc
from fractions import Fraction as Q
from itertools import product,combinations,permutations
from math import prod,factorial
from random import Random
from hashlib import sha256
import json,sys
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def det(A):return sum((-1)**sum(x>y for i,x in enumerate(p) for y in p[i+1:])*prod(A[i][j] for i,j in enumerate(p)) for p in permutations(range(len(A))))
def run(save):
    h=[tuple(map(int,r)) for r in H];total=tuple(sum(m*v[j] for m,v in zip(PAT,h)) for j in range(4));parts=[]
    for c in product(*(range(m+1) for m in PAT)):
        if not any(c) or c==PAT:continue
        parts.append(tuple(sum(m*k[j] for m,k in zip(c,h)) for j in range(4)))
    assert all(any(a*total[k]!=v[k]*total[j] for j,a in enumerate(v) for k in range(4)) for v in parts)
    rng=Random(63179)
    for trial in range(1024):
        U=[[Q(int(i==j)) for j in range(3)] for i in range(3)]
        for t in range(5):
            i,j=rng.sample(range(3),2);m=rng.choice([-2,-1,1,2]);U[i]=[a+m*b for a,b in zip(U[i],U[j])]
        U[0]=[v*Q(total[0],TARGET[0]) for v in U[0]]
        def center(v):
            a=Q(v[0],total[0]);z=[v[j]-a*total[j] for j in (1,2,3)]
            return tuple(a*x+(dot(U[j-1],z) if j else 0) for j,x in enumerate(TARGET))
        vals=[dot(r,center(v)) for v in parts for r in RHO]
        if all(vals):break
    else:raise ValueError('regular center')
    C=[list(r) for r in zip(*(center(tuple(int(i==j) for i in range(4))) for j in range(4)))];assert det(C)==1 and center(total)==TARGET
    mass=set()
    for v in parts:
        a,b=[dot(r,center(v)) for r in RHO]
        mass.update((-a/b,-b/a))
    rec=dict(input_momenta=h,multiplicities=PAT,total=total,target=TARGET,center=[[str(v) for v in r] for r in C],centered_momenta=[list(map(str,center(k))) for k in h],trial=trial,proper_occupation_subtotals=len(parts),distinct_momenta=len(set(parts)),minimum_absolute_recoil_pairing=str(min(map(abs,vals))),finite_pencil_mass_roots=list(map(str,sorted(mass))),ordinary_weight='For the fully polarized eight-slot raw convention divide each occupation-coefficient weight by 2! 2! = 4.',pins={p.name:v for p,v in hc.PINS.items()})
    if save:(hc.HERE/'harmonic-center.json').write_text(json.dumps(rec,indent=2)+'\n',encoding='ascii')
    print('harmonic center',total,trial,'proper',len(parts),'distinct',len(set(parts)),'least recoil',min(map(abs,vals)),'two-chart mass roots',len(mass),'determinant',det(C),flush=True)
if __name__=='__main__':run('--save' in sys.argv)

