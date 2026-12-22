"""A17 hashes, regenerated exact results, and version-pinned source verification.

Use -B. All commands print JSON without writing. Network mode reads PDF bytes
only in memory. The replay timing is informational and is never a pass condition.
"""
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
from subprocess import run
from time import perf_counter
import json
import os
import sys

WORK=Path(__file__).resolve().parent
TRACK=WORK.parent
TESTS=('loop_measure','theta_jet','cyclic_extension','physical_cut','component_budget',
       'independent_shifts','horizontal_shifts','source_filtration','primary_budget',
       'cut_sewing','hamiltonian_pilot')
REFERENCES=('1212.5175','1412.5983','1001.0112','1105.0127','1804.06979',
            '1705.06316','1606.08171','2508.19748','hep-th/0503075','2111.01162',
            'hep-th/0201151')
BASE=('inbox/INSTR-A-0017.md','../PROTOCOL.md','outbox/REPORT-A-0003.md',
      'outbox/REPORT-A-0012.md','outbox/REPORT-A-0013.md','outbox/REPORT-A-0015.md',
      'outbox/REPORT-A-0016.md','../two-loop-B/outbox/REPORT-B-0009.md',
      '../two-loop-B/outbox/NOTE-B-0009-34.md','../two-loop-B/outbox/REPORT-B-0010.md',
      '../../work/audit-paper3-g1/AUDIT-paper3-g1.md','../../work/audit-paper3-g2/AUDIT-paper3-g2.md',
      '../../work/two-loop-strategy/TWO-LOOP-PROOFS.md',
      'work/A0003-pentagon.json','work/A0003-angular.json','work/physical_gravitino_cut.py',
      'work/A0016_geometry.py','work/A0016_residues.py','work/A0016_angular_face.py',
      'work/A0016_sources.py','work/A0016-manifest.json','work/A0016-verification.json',
      'work/A0016-primary-sources.json','work/A0016-source-recheck.json',
      'work/A0016-finite-koszul.json','work/A0016-finite-model.json','work/A0016-cubic-face.json',
      'work/A0017-primary-supplement.json','work/A0017-strategy-sources.json',
      'work/A0017-source-recheck.json','work/A0017_verify.py')


def data(fname):
    return json.loads((WORK/fname).read_bytes())


def receipt(test):
    return 'A0017-'+test.replace('_','-')+'.json'


def digest_map():
    files=list(BASE)
    files.extend('outbox/NOTE-A-0016-'+str(i)+'.md' for i in range(2,7))
    files.extend('outbox/NOTE-A-0017-'+str(i)+'.md' for i in range(1,10))
    for s in TESTS:files.extend(('work/A0017_'+s+'.py','work/'+receipt(s)))
    assert len(set(files))==len(files)
    return {path:sha256((TRACK/path).read_bytes()).hexdigest() for path in files}


def sources():
    main=[r for r in data('A0016-primary-sources.json') if r['arxiv'].rsplit('v',1)[0] in REFERENCES]
    assert len(main)==len(REFERENCES)
    return main+data('A0017-primary-supplement.json')+data('A0017-strategy-sources.json')['versioned_PDFs']


def online():
    from A0016_sources import fetch
    checked={}
    for row in sources():
        payload=fetch(row['pdf_url'])
        h=sha256(payload).hexdigest()
        assert h==row['pdf_sha256'] and len(payload)==row['pdf_bytes'],row['arxiv']
        checked[row['arxiv']]=dict(sha256=h,bytes=len(payload))
    return checked


def check(replay):
    hashes=digest_map()
    assert hashes==data('A0017-manifest.json')
    catalog=sources()
    assert len(catalog)==15 and all(data('A0017-source-recheck.json')[r['arxiv']]['sha256']==r['pdf_sha256'] for r in catalog)
    theta=data(receipt('theta_jet'))
    assert [theta[k] for k in ('raw_normal_pole','two_loop_measure_zero_order','quotient_spin_D_zero_order',
                               'effective_normal_pole','fourth_normal_jet_residue','first_holomorphic_test_degree_hit')]==[31,4,12,15,0,10]
    assert [f['full_five_internal_one_external_spin_sum'] for f in theta['exact_control_fixtures']]==[-5232734330880,13273057357824]
    cyclic=data(receipt('cyclic_extension'))
    assert Q(cyclic['exposed_face_raw'])+Q(cyclic['exposed_face_contact'])==0 and cyclic['exact_graded_extension_tests']==2220
    native=data(receipt('physical_cut'))
    assert native['reference_plus_minus']==data('A0003-pentagon.json')['reference_invariance']==['16307453952']*2
    assert Q(data('A0003-angular.json')['angular_projection'])==-Q(2**34,7)
    cut=data(receipt('cut_sewing'))
    assert cut['physical_rank_one']['one_state_cycle']=='403701760'
    assert cut['little_group_slides']['associative_image_dimension']==128**2
    assert all(r['first_nonzero_order']==1 for r in data(receipt('source_filtration'))['physical_three_form_cases'])
    upper=data(receipt('component_budget'))['upper_source']
    assert (upper['minimum_raw_r_necessary_for_any_upper'],upper['minimum_conversions_when_intrinsic_k_is_six'])==(18,12)
    assert data(receipt('primary_budget'))['connected_two_loop_Ward_primary_source']['minimal_common_cone_raw_r']==9
    assert data(receipt('independent_shifts'))['shifted_exterior']['normalized_angular_residues']==['729/1163800','1/1163800','0']
    assert data(receipt('horizontal_shifts'))['angular_unit_moment']=='1/9791320'
    assert Q(data(receipt('hamiltonian_pilot'))['single_heat_kernel_coefficient'])==Q(1,52069313721600)
    info=dict(inputs_pinned=len(hashes),primary_PDFs_refetched=len(catalog),
              exact_replays=[],replay_wall_seconds={},full_two_loop_measurements=0)
    if replay:
        env={**os.environ,'PYTHONDONTWRITEBYTECODE':'1','OMP_NUM_THREADS':'1','OPENBLAS_NUM_THREADS':'1'}
        for test in TESTS:
            if any((p/x).is_file() for p in (TRACK,TRACK.parent) for x in ('PAUSE','STOP')):
                raise SystemExit('Track control active')
            t=perf_counter()
            child=run([sys.executable,'-X','utf8','-B',str(WORK/('A0017_'+test+'.py'))],
                      cwd=TRACK,env=env,capture_output=True,check=True)
            assert json.loads(child.stdout)==data(receipt(test)),test
            info['replay_wall_seconds'][test]=round(perf_counter()-t,3)
            info['exact_replays'].append(test)
    return info


if __name__=='__main__':
    if any((p/x).is_file() for p in (TRACK,TRACK.parent) for x in ('PAUSE','STOP')):
        raise SystemExit('Track control active')
    mode=sys.argv[1] if len(sys.argv)>1 else 'check'
    if mode not in ('sources','manifest','check','replay'):raise SystemExit('Use sources, manifest, check, or replay')
    answer=online() if mode=='sources' else digest_map() if mode=='manifest' else check(mode=='replay')
    print(json.dumps(answer,indent=2))
