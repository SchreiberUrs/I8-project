"""Exact first-normal-jet reconstruction of a two-form at s0.
This certifies a reconstruction operator, not the uncomputed residual jet.
L(k)_(alpha,a)=J_(alpha,b) k_(b,a). Kernel is span U.
Set k_68=0 to choose a chart representative.
"""
import secondary_exact as e
import numpy as np,json
from math import lcm
from fractions import Fraction as Fr
from pathlib import Path
root=Path(__file__).parent
L=np.zeros((32,11,55),dtype=np.int64)
for j,(b,a) in enumerate(e.pairs):
    L[:,a,j]=e.JV[:,b]
    L[:,b,j]=-e.JV[:,a]
L=L.reshape(352,55)
u=np.array([e.bi(ij) for ij in e.pairs],dtype=np.int64)
assert not np.any(L@u)
gauge=e.pid[(6,8)];keep=[i for i in range(55) if i!=gauge]
basis=e.basis_rows(L[:,keep]);assert len(basis)==54
P=np.zeros((55,352),dtype=object)
for piv,(row,origin) in sorted(basis.items(),reverse=True):
    vec=np.array([origin.get(a,Fr(0)) for a in range(352)],dtype=object)
    for col,val in row.items():
        if col!=piv:vec-=val*P[keep[col]]
    P[keep[piv]]=vec
projector=np.eye(55,dtype=object)
projector[:,gauge]-=u.astype(object)/Fr(int(u[gauge]))
assert np.array_equal(P@L,projector)
assert np.array_equal(L@projector,L)
assert not np.any(P[gauge])
den=lcm(*(Fr(v).denominator for v in P.flat))
assert all((Fr(v)*den).denominator==1 for v in P.flat)
P2=np.array(P*den,dtype=np.int64)
assert np.array_equal(P2@L,den*projector)
report={'scope':__doc__,'status':'PASS','rank_J':len(e.basis_rows(e.JV)),
 'rank_L':54,'kernel_dimension':1,'kernel':'U_ab','gauge_pair':[6,8],
 'P_denominator':den,'P_nonzero_entries':int(np.count_nonzero(P2)),
 'identities':['L U=0','P L=Id-U e68^T/U68','L P L=L','(P r)_68=0'],
 'use':'For an actual polynomial residual r_a=V^b k_ba that vanishes on the cone, differentiate in all 32 ambient spinor directions and evaluate at s0. Then k_chart=P partial_s r gives the true restriction modulo U. The required residual jet has not yet been computed.',
 'global_caution':'This fixed-spinor gauge is not a covariant polynomial gauge. Its U ambiguity becomes a spinorial-exact shift only when the scalar coefficient has an admissible global covariant polynomial lift. The chart operator alone does not determine the global g04 cohomology class; do not discard polynomial extension and equivariance conditions.',
 'leading_cubic':'At field degree three, k16=z is already an actual cycle and the quartic source vanishes. No unknown quartic off-cone completion is needed to form the first normal jet of -d1 z.'}
(root/'k25_chart_reconstruction.json').write_text(json.dumps(report,indent=2),encoding='utf-8')
np.savez_compressed(root/'k25_chart_reconstruction.npz',L=L,P_numerator=P2,P_denominator=den,U=u)
print(json.dumps(report,indent=2))
