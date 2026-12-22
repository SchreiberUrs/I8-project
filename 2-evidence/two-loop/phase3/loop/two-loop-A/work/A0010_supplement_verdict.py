"""Check the characteristic-zero implications of the completed 3210 return."""
from A0010_collision_sum import main as assemble
from A0010_verify_matrix import read,W,controls
from replay_A0010 import digest
from fractions import Fraction as Q
import json
def main():
    controls()
    r=assemble();assert r==read(W/'A0010-collision-sum.json')
    c=list(map(Q,r['functional']))
    v=read(W/'A0010-tail-splitting.json')
    assert v['determinant_mod_65537']==31933
    m=read(W/'A0010-matrix-final.json')
    assert m['rank_lower_bound_over_Q']==3
    result=dict(functional=r['functional'],fixed_minus_short_fill=r['fixed_minus_candidate_fill'],
                established_3210_homogeneous_rank_lower_bound=3,
                established_3330_plus_3210_homogeneous_rank_lower_bound=4)
    if not any(c[1:]):
        result['exact_3210_homogeneous_rank']=3
        result['exact_3330_plus_3210_homogeneous_rank']=4
        result['exact_3210_augmented_rank']=3+int(bool(c[0]))
        result['exact_3330_plus_3210_augmented_rank']=4+int(bool(c[0]))
        result['one_sextic_fill_exists_for_3330_and_all_four_3210_reads']=not bool(c[0])
    names=['A0010-certificate.json','A0010-3210-collision-complete-Q.json','A0010-3210-collision-poles-Q.json',
           'A0010-collision-sum.json','A0010-collision-pole-sum.json','A0010-tail-splitting.json','A0010-matrix-final.json',
           'A0010_collision_merge.py','A0010_collision_sum.py','A0010_supplement_verdict.py']
    opt=W/'A0010_supplement_reverse.py'
    if opt.is_file():names.append(opt.name)
    result['sha256']={n:digest(W/n) for n in names}
    return result
if __name__=='__main__':print(json.dumps(main(),indent=2))
