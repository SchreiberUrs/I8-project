"""A triangular two-by-two global lower-transport minor. Its upper
right entry need not be calculated, but must have good reduction. Check
every angular chart needed to evaluate it at a fixed generic 3330 flag."""
from A0010_flags import *
from A0010_thin import mix
from A0010_sew import F as Rat
import A0010_modcut as cut
def main():
    controls();rec=json.loads((W/'A0010-3210-extended-flag0.json').read_bytes())
    assert set(rec['summary'])==set('3456')
    vals=np.sum(np.vstack([np.array(q) for q in rec['summary'].values()]),axis=0)%P
    assert vals.tolist()==[0,0,12712,0]
    old=cut.alpha
    try:
        cut.alpha={3:3,4:0,5:0,6:0}
        charts=[[shortlist(j,th,0) for th in range(5)] for j in range(3,7)]
        assert all(d is not None for c in charts for d in c)
    finally:cut.alpha=old
    chi=W.parents[2]/'work/two-loop/chi9-seven'
    ker=[[Rat(x) for x in r] for r in json.loads((chi/'SEXTIC-HOMOGENEOUS-KERNEL.json').read_bytes())['kernel']]
    assert all(v.denominator%P for r in ker for v in r)
    gravity=json.loads((W/'A0010-graviton-soft.json').read_bytes())['reference_and_eight_lower']
    h1=int(gravity[2]);assert h1==-1512
    d=(h1*int(vals[2]))%P;assert d
    return dict(rows=['normalized 3330','3210 flag 0'],columns=['h1',mix[0]],modulus=P,
          triangular_matrix=[[h1%P,'p-integral, unneeded'],[int(vals[1]),int(vals[2])]],
          determining_minor_mod_p=d,certified_rational_rank_lower_bound=2,
          tested_3330_common_directions=charts,tested_attachment_charts=120,
          homogeneous_denominators_are_units=True)
if __name__=='__main__':print(json.dumps(main(),indent=2))

