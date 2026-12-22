"""Differentiate the actual first lift in the W^2 DF bosonic sector.

Qrho_W = (1/2) Wmat*s; g13 = -L(12 Qc)/12.
At this sector d0c=0 since c contains two fermionic fields.
This constructs R14=Q g13 coefficientwise, not yet a dimension-two S2.
"""
from collections import defaultdict,Counter
from fractions import Fraction as F
from pathlib import Path
import json,time,sys
import numpy as np
import actual_cubic_first_lift as a
from actual_cubic_spinor_descent import inputs
from polynomial_koszul_lift import quintic_lift,tau
from dimension_half_geometric_factorization import weight
root=Path(__file__).parent

def main():
    seed=int(sys.argv[1]) if len(sys.argv)>1 else 81041
    start=time.time();_,W,DF,_,_=inputs(seed);wm=a.c.Wmat(W);out=defaultdict(F);checks=[]
    if '--mixed' in sys.argv:
        W=sum((a.sample(seed+j)[1] for j in range(6)),np.zeros_like(W))
        DF=sum((a.sample(seed+20+j)[2] for j in range(4)),np.zeros_like(DF))
        wm=a.c.Wmat(W)
    active=[i for i in range(32) if np.any(wm[:,:,:,i])]
    for i in active:
        R=wm[:,:,:,i]
        src=a.source(R,W,DF,progress=False);lift=quintic_lift(src)
        assert tau(lift)==src
        for (v,mon),co in lift.items():out[v,tuple(sorted(mon+(i,)))]+=-co/F(24)
        checks.append({'spinor_derivative_index':i,'source_terms':len(src),'lift_terms':len(lift)})
        print('actual second derivative',i,len(a.clean(out)),time.time()-start,flush=True)
    out=a.clean(out);closed=tau(out);assert not closed,('tau R14 nonzero',len(closed))
    report={'status':'PASS_ACTUAL_BOSONIC_TORSION_SOURCE','sector':'W^2 DF','seed':seed,'terms':len(out),'tau_R14_zero_exact':True,
       'R14':[[i,list(mon),str(co)] for (i,mon),co in sorted(out.items())],'derivative_checks':checks,'seconds':time.time()-start,
       'scope':'Leading cubic bosonic W^2 DF sector, on recorded admissible W and DF. All spinor coefficients exact. Not universal input-jet coverage; not S2; physical normalization not restored.'}
    suffix='_mixed' if '--mixed' in sys.argv else ''
    (root/f'actual_bosonic_torsion_source_{seed}{suffix}.json').write_text(json.dumps(report,indent=2));np.savez_compressed(root/f'actual_bosonic_torsion_source_{seed}{suffix}_inputs.npz',W=W,DF=DF)
    print({k:v for k,v in report.items() if k not in ['R14','derivative_checks']},flush=True)

if __name__=='__main__':main()
