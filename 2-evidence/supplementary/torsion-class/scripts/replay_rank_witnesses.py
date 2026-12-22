"""Replay saved nonzero minors, optionally recomputing the tensor evaluations.
Run with --tensors for the slower exact contraction replay.
"""
from pathlib import Path
import json,math,sys,hashlib
import numpy as np
import seven_quartic_probe as q
ROOT=q.ROOT
def minor(A,rows,cols):
    return q.detmod(A[np.ix_(rows,cols)])
def main():
    assert all(q.P%d for d in range(2,math.isqrt(q.P)+1))
    reports=[]
    p=ROOT/'certificates/seven-quartic-rank.json'
    rep=json.loads(p.read_text());a=np.load(ROOT/'certificates/seven-quartic-evaluations.npz')
    assert minor(a['domain'],rep['domain_minor_rows'],list(range(26)))==rep['domain_determinant_mod_prime']!=0
    assert minor(a['closure'],rep['closure_minor_rows'],rep['closure_minor_columns'])==rep['closure_determinant_mod_prime']!=0
    if '--tensors' in sys.argv:
        data=json.loads((ROOT/'certificates/seven-quartic-basis.json').read_text())
        F,QF,h=q.fixtures();assert h==data['input_sha256']
        for j,it in enumerate(data['patterns']):
            assert np.array_equal(q.evaluate(it,F).reshape(-1),a['domain'][:,j])
            assert np.array_equal(q.evaluate(it,F,QF).reshape(-1),a['closure'][:,j])
        assert q.MAX_BOUND*4*11*int(np.max(np.abs(q.B[2])))<2**63
    reports.append({'name':'quartic','rank':26,'tensor_replay':'--tensors' in sys.argv})
    p=ROOT/'certificates/seven-cubic-rank.json'
    if p.exists():
        rep=json.loads(p.read_text());a=np.load(ROOT/'certificates/seven-cubic-evaluations.npz')
        assert minor(a['closure'],rep['minor_rows'],rep['minor_columns'])==rep['determinant_mod_prime']!=0
        meta=json.loads((ROOT/'certificates/seven-cubic-basis.json').read_text())
        assert meta['complete']
        off=0
        for dim,rows in zip([11,28,62],meta['sector_rows']):
            assert minor(a['domain'],rows,list(range(off,off+dim)))!=0
            off+=dim
        if '--tensors' in sys.argv:
            from free_tensor_fixtures import fixtures as cubic_fixtures
            from seven_cubic_probe import domain,derivative
            cubic_data,cubic_info=cubic_fixtures(40)
            assert cubic_info==meta['fixture']
            for j,it in enumerate(meta['patterns']):
                assert np.array_equal(domain(it,cubic_data).reshape(-1),a['domain'][:,j])
                assert np.array_equal(derivative(it,cubic_data),a['closure'][:,j])
        reports.append({'name':'cubic-outgoing','rank':rep['closure_rank_lower_bound']})
    p=ROOT/'certificates/seven-cubic-incoming.npz'
    if p.exists():
        rep=json.loads((ROOT/'certificates/seven-cubic-incoming.json').read_text())
        a=np.load(p)['images'];assert minor(a,rep['minor_rows'],list(range(a.shape[1])))==rep['determinant_mod_prime']!=0
        if '--tensors' in sys.argv:
            from seven_cubic_incoming import image
            if 'cubic_data' not in locals():
                from free_tensor_fixtures import fixtures as cubic_fixtures
                cubic_data,cubic_info=cubic_fixtures(40)
            assert cubic_info==rep['fixture']
            for j,it in enumerate(rep['patterns']):assert np.array_equal(image(it,cubic_data),a[:,j])
        reports.append({'name':'cubic-incoming','rank':rep['rank_lower_bound']})
    p=ROOT/'certificates/seven-quadratic-rank.json'
    if p.exists():
        rep=json.loads(p.read_text());a=np.load(ROOT/'certificates/seven-quadratic-evaluations.npz')
        assert minor(a['outgoing'],rep['outgoing_minor_rows'],rep['outgoing_minor_columns'])==rep['outgoing_determinant_mod_prime']!=0
        assert minor(a['incoming'],rep['incoming_minor_rows'],list(range(a['incoming'].shape[1])))==rep['incoming_determinant_mod_prime']!=0
        meta=json.loads((ROOT/'certificates/seven-quadratic-basis.json').read_text())
        assert meta['complete'];off=0
        for dim,rows in zip([2,2,2,2,9],meta['sector_rows']):
            assert minor(a['domain'],rows,list(range(off,off+dim)))!=0
            off+=dim
        if '--tensors' in sys.argv:
            from quadratic_fixtures import fixtures as quadratic_fixtures
            from seven_quadratic_probe import domain,derivative,incoming_image
            quadratic_data,quadratic_info=quadratic_fixtures()
            assert quadratic_info==meta['fixture']
            for j,it in enumerate(meta['patterns']):
                assert np.array_equal(domain(it,quadratic_data),a['domain'][:,j])
                assert np.array_equal(derivative(it,quadratic_data),a['outgoing'][:,j])
            inc=json.loads((ROOT/'certificates/seven-quadratic-incoming.json').read_text())
            for j,it in enumerate(inc['patterns']):assert np.array_equal(incoming_image(it,quadratic_data),a['incoming'][:,j])
        reports.append({'name':'quadratic','ranks':[rep['incoming_rank_lower_bound'],rep['outgoing_rank_lower_bound']]})
    assert q.MAX_BOUND*528<2**63
    result={'status':'PASS','exact_modulus_prime':q.P,'tensor_replay':'--tensors' in sys.argv,'verified':reports,'max_contraction_integer_bound':q.MAX_BOUND,'aggregate_bound_multiplier':528}
    if '--tensors' in sys.argv:(ROOT/'certificates/rank-replay.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))
if __name__=='__main__':main()
