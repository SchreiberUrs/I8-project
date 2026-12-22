"""W20 specialization of the pure-vertex retraction at every possible number of soft legs."""
from pathlib import Path
from hashlib import sha256
from itertools import product
import json
W=Path(__file__).resolve().parent
BASE=Path(__import__('pathlib').Path(__file__).resolve().parents[3]/'vendor/Codex')
ARCH=BASE/'2026-11-08/continue-the-i8-deformation-proof-project/outputs'
def run():
    tables={}
    # vertex types (transverse weight, ell slots, exterior-four indicator)
    types=((3,0,0),(2,1,0),(4,0,1),(3,1,1))
    for b in range(6):
        N=5-b;hist={};hits=[]
        for gamma in product(range(4),repeat=b):
            t,e,b4=[sum(types[i][j] for i in gamma) for j in range(3)]
            assert t+e==3*b+b4 and t>=2*b
            d=20-b-e
            key=(b4,e,t);hist[key]=hist.get(key,0)+1
            if 4+d!=3*N+t:continue
            assert b+b4==9
            # With no hard relative variable, its polynomial degree must be 0.
            if not N and d:continue
            hits.append([gamma,d])
        assert not hits
        tables[b]=dict(relative_hard_modes=N,vertex_tensor_choices=4**b,
                       zero_order_resonance_with_variable_degree=hits,
                       candidates_before_no_variable_check=[b4 for b4 in range(b+1) if b+b4==9],
                       minimum_required_hard_degree=20-2*b,
                       j_positive_hidden_upper_at_j_one=6-2*N-2*b-4)
    files=[Path(__file__),BASE/'i8u4/project/work/continuation-until-notice-2026-11-04/four-five-point-high-weight-ward-comparison.md']
    for t in ('094927','1139','122421','122850','123025','124729','125120','125454','125955','130250'):
        paths=list(ARCH.glob('I8-all-order-20261109-'+t+'*.md'));assert len(paths)==1,(t,paths)
        files+=paths
    doc=dict(legs=7,physical_weight=20,branches=tables,
             origin_highest_omitted_momentum_power={'ghost0_weight20':14,'ghost1_weight41over2':14,'ghost2_weight21':15},
             inputs={str(p):sha256(p.read_bytes()).hexdigest() for p in files})
    p=W/'B7-soft-resonance.json';p.write_text(json.dumps(doc,indent=1)+'\n')
    print('pure all-vertex retained j=0',[(k,len(t['zero_order_resonance_with_variable_degree'])) for k,t in tables.items()],sha256(p.read_bytes()).hexdigest())
if __name__=='__main__':run()
