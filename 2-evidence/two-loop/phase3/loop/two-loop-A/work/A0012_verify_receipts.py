"""Verify final report figures and source hashes; index deterministic A0012
scripts and numerical certificates, with all track writes handled by caller.
"""
from pathlib import Path
from hashlib import sha256
import gzip,json,ast
from fractions import Fraction as F
R=Path(__file__).parent;T=R.parent;W=T.parents[1];public=W.parent/'I8'
def h(p):return sha256(p.read_bytes()).hexdigest()
def get(name):return json.loads((R/('A0012-'+name+'.json')).read_bytes())
def main():
    assert not any((p/q).exists() for p in (T,T.parent) for q in ('STOP','PAUSE'))
    a=get('schwinger-check');g=get('graph-adjoint');p=get('price');v=get('grouped-price');u=get('upper-payload-231')
    for name,dig in a['inputs'].items():assert h(R/name)==dig
    original=Path(__file__).resolve().parents[3]/'vendor/Codex/I8-allorder/night-rank4'
    cert=public/'2-evidence/provenance/collab/certificates/order3-centered-separation/order3-centered-separation.zip'
    for name,dig in g['inputs'].items():assert h(cert if name==cert.name else original/name)==dig
    assert a['ordinary_box']==[438,-53,'1/277992000'] and a['ordered_scalar_checks']==27965 and a['marked_polarized_checks']==147
    assert g['normalized_reference_read']=='1' and g['homogeneous_uppers']==430 and g['identity_Q']==787
    assert get('adjoint-circuit')['exact_column_readings']==['0']*11+['1']
    assert get('quadratic-chart')['local_chart_rank']==4 and get('quadratic-chart')['all_reconstructed_entries']==462
    files=[('graph-adjoint-coefficients.json.gz',g['coefficients_sha256']),('upper-payload-231.jsonl.gz',u['raw_sha256']),
        ('signed-cs-poly-0.json.gz',get('signed-cs-word-0')['numerator_sha256'])]
    for name,dig in files:assert sha256(gzip.decompress((R/('A0012-'+name)).read_bytes())).hexdigest()==dig
    assert h(R/u['file'])==u['compressed_sha256']
    assert get('short-bubble-holdouts')['isotropic_coefficients']==['-26','-64/3'] and get('complete-short-bubble')['summed_anisotropy']=='0'
    assert get('upper-normal-operator')['exact_checks']==182 and get('full-moment-table')['count']==801735
    tot=0
    for s in ('direct','tomography','upper_lower'):
        n1=p['inventory'][s]['number'];x,y,z=v['inventory'][s]['counts']
        assert [x+4*z,y+2*z]==n1
    for k,y in v['screened_top'].items():
        assert [a+b for a,b in zip(y['retained'],y['removed'])]==p['top'][k]['numbers'];tot+=sum(y['removed'])
    assert tot==7296065280 and p['ambient_rank']==[11006088128519218140,11006707664537367033]
    stable={f for f in R.glob('A0012*') if f.is_file() and 'progress' not in f.name and f.name!='A0012-final-manifest.json'}
    pending=[f for f in stable if f.suffix=='.py'];seen=set(pending)
    while pending:
        f=pending.pop()
        for a in ast.walk(ast.parse(f.read_text(encoding='utf-8-sig'))):
            names=[a.module] if isinstance(a,ast.ImportFrom) and a.module else [z.name for z in a.names] if isinstance(a,ast.Import) else []
            for name in names:
                path=R/(name.split('.')[0]+'.py')
                if path.exists() and path not in seen:pending.append(path);seen.add(path);stable.add(path)
    external=[cert,original/'gram-common-factor-6.npz',original/'gram-affine-ward-6.npz',
        W/'work/two-loop-strategy/TWO-LOOP-STRATEGY.md',W/'work/two-loop-strategy/TWO-LOOP-PROOFS.md',
        W/'work/two-loop-strategy/verify_detector_support.py',public/'2-evidence/two-loop/gateA/GATE-A2.md',public/'2-evidence/two-loop/gateA/A2-clifford-lab.py']
    print(json.dumps(dict(checks='A12.1 scalar and tensor controls, exact adjoints, three compressed payloads, complete short-bubble identity, ordinary count accounting and rank bounds',
       source_and_receipt_sha256={f.name:h(f) for f in sorted(stable)},external_inputs={str(f):h(f) for f in external},
       notes={f.name:h(f) for f in sorted((T/'outbox').glob('NOTE-A-0012-*.md'))},instruction=h(T/'inbox/INSTR-A-0012.md')),indent=2))
if __name__=='__main__':main()
