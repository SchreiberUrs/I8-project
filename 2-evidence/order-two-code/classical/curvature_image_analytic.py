"""Compact exact proof of the G2 curvature image at s=1+e012.
Verifies the bilinear factorization B2=-2i beta, B6=-2i beta wedge Psi,
and the 21-dimensional coassociative projector, without GAMMA.
"""
import clifford_exact as p
from itertools import combinations
from pathlib import Path
import json

W=(0,1,2,3,4,5,10)
beta={(6,8):p.ZI(1),(6,9):p.I,(7,8):p.I,(7,9):p.ZI(-1)}
psi={(0,1,2,3):-1,(0,1,4,5):-1,(0,2,4,10):1,
     (0,3,5,10):-1,(1,2,5,10):-1,(1,3,4,10):-1,(2,3,4,5):-1}
bi=p.make_bilinear({0:1,7:1})
for I in combinations(range(11),2):assert bi(I)==-2*p.I*beta.get(I,0)
for I in combinations(range(11),6):
    value=p.ZI()
    for ab in combinations(I,2):
        cd=tuple(x for x in I if x not in ab)
        value+=p.sign(ab+cd)*beta.get(ab,0)*psi.get(cd,0)
    assert bi(I)==-2*p.I*value
def four(seq):
    if len(set(seq))<4:return 0
    return p.sign(seq)*psi.get(tuple(sorted(seq)),0)
pairs=list(combinations(W,2))
J=[[four(ab+cd) for cd in pairs] for ab in pairs]
assert all(sum(J[a][k]*J[k][b] for k in range(21))+J[a][b]==2*(a==b)
           for a in range(21) for b in range(21))
assert sum(J[a][a] for a in range(21))==0
for col in range(21):
    action=[p.ZI() for _ in range(32)]
    for row,ab in enumerate(pairs):
        coefficient=J[row][col]+2*(row==col)
        for m in (0,7):
            out,z=p.apply(ab,m);action[out]+=coefficient*z
    assert all(z==0 for z in action)
report={'status':'PASS','B2_factorization':True,'B6_factorization':True,
    'Psi_nonzero_components':{','.join(map(str,k)):v for k,v in psi.items()},
    'J_polynomial':'J^2+J-2 Id=0','J_trace':0,'eigenvalue_multiplicities':{'1':14,'-2':7},
    'projected_spinor_action_zero':True,'curvature_formula':'Rhat_W=-2i(2 alpha+J alpha)=-6i Pi14 alpha',
    'alpha':'alpha_ab=F_ab68+i F_ab69+i F_ab78-F_ab79',
    'arithmetic':'exact Gaussian integers; all 55 B2 and 462 B6 components and 21 projector columns'}
print(json.dumps(report,indent=2))
Path(__file__).with_name('curvature-image-analytic.json').write_text(json.dumps(report,indent=2))
