from fractions import Fraction as F
import json, numpy as np
from pathlib import Path
import test_extended_cycles as q
root=Path(__file__).resolve().parent
terms=json.loads((root/'cubic19.json').read_text())['terms']
q.patterns=terms
maps=q.maps(q.p.Dr)
val=sum(int(t['c'])*(m.astype(object)@q.p.rvec) for t,m in zip(terms,maps))/F(q.scale)
print('Literal contraction from the designated derivative',list(map(str,val)),flush=True)
assert val[8]==val[9]==F(128,9)
assert all(x==0 for i,x in enumerate(val) if i not in (8,9))
report=json.loads((root/'secondary_witness_independent.json').read_text())
expected=np.array([F(b)-F(a) for a,b in zip(report['covariance_prediction_Xtranspose_Khat'],report['required_source_6Bhat'])],dtype=object)
assert np.array_equal(54*val,expected)
print('The coefficient in cubic19.json leaves residual',str(expected[8]-val[8]),'in stripped units.')

