"""Authenticate the track-B evidence, check its arithmetic, or regenerate the B11 certificates."""
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
from zipfile import ZipFile
import argparse,importlib,json,subprocess,sys
import numpy as np
W=Path(__file__).resolve().parent
PROJ=W.parents[2];CHI=PROJ/'work/two-loop/chi9-seven';AUD=PROJ/'work/note9-check'
ARC=PROJ/'vendor/Codex/2026-11-08/continue-the-i8-deformation-proof-project/work'
ZIP=PROJ/'I8-all-order-handoff-20261110.zip'
MAN=W/'B11-manifest.json';RECEIPT=W/'B11-verification.json'
EXCLUDE={MAN.name,RECEIPT.name,'B11-delivery-hashes.json'}
def dig(path):
    h=sha256()
    with path.open('rb') as fp:
        for chunk in iter(lambda:fp.read(1024*1024),b''):h.update(chunk)
    return h.hexdigest()
def rel(p):return p.resolve().relative_to(PROJ).as_posix()
def read(name):return json.loads((W/name).read_bytes())
def qmod(q,p):
    v=Q(q);return v.numerator*pow(v.denominator,-1,p)%p
def roots():return [W,CHI,CHI/'work/source',CHI/'work/hooks',CHI/'work/quotient',CHI/'work/angular-couplings',CHI/'work/symmetric-contact-block',ARC,AUD/'scripts',AUD/'results',AUD,W.parent/'outbox',W/'B11-runtime',PROJ/'archive']
def seal():
    from B11_hook_reference import setup
    setup()
    for n in ('B11_bound','B11_geometry','B11_true_contacts','B11_row_signs','B11_released_hook','B11_published_later',
              'B5_fourspan_cluster_five','B5_fourspan_scalar','n9_phi_driver','n9_high_angular_lib'):
        importlib.import_module(n)
    files={p.resolve() for p in W.glob('B11*') if p.is_file() and p.suffix in ('.py','.json','.npz') and p.name not in EXCLUDE}
    files.update(p.resolve() for p in (W/'B11-runtime').glob('*.py'))
    inputs=set();members={}
    for path in sorted(files):
        if path.suffix!='.json':continue
        data=json.loads(path.read_bytes())
        for name,hashval in data.get('inputs',{}).items():
            found=[d/name for d in roots() if (d/name).is_file() and dig(d/name)==hashval]
            assert found,(path,name,hashval)
            candidate=found[0].resolve()
            if candidate not in files:inputs.add(candidate)
        for f in data.get('integral_flags',[]):
            k=CHI/'work/symmetric-contact-block'/f['source'];assert dig(k)==f['source_sha256'];inputs.add(k.resolve())
        for field in ('archive_members','zip_members'):
            for name,h in data.get(field,{}).items():
                assert members.setdefault(name,h)==h
    for m in sys.modules.values():
        p=getattr(m,'__file__',None)
        if p:
            f=Path(p).resolve()
            if f.is_relative_to(PROJ) and f.is_file() and f not in files and 'runtime-local' not in f.parts:
                inputs.add(f)
    extra=[PROJ/'archive/patch_paths.py',AUD/'SHA256SUMS.txt',AUD/'REPORT-note9.md',
      W.parent/'inbox/INSTR-B-0011.md',W.parent/'inbox/INSTR-B-0012.md',CHI/'HIGH-ANGULAR-BLOCKS.md',
      CHI/'CHI9-SEVEN.md',CHI/'EXACT-ANGULAR-COUPLINGS.json',W.parent/'outbox/REPORT-B-0007.md',
      W.parent/'outbox/NOTE-B-0005-5.md',W.parent/'outbox/NOTE-B-0005-6.md',W.parent/'outbox/NOTE-B-0005-9.md',
      *[PROJ/'vendor/Codex/I8r13/research/outputs'/f for f in (
        'I8-order3-20261108-104331Z-seven-positive-gram-defects.md','I8-order3-20261108-105235Z-exact-leading-gram-target.md',
        'I8-order3-20261108-153359Z-seven-wave-fixed-six-plane-certificate.md','I8-order3-20261108-154454Z-eleven-dimensional-gram-square-annihilator.md',
        'I8-order3-20261108-160849Z-fourier-reduced-first-gram-pole.md','I8-order3-20261108-161902Z-two-angular-copies-separated.md',
        'I8-order3-20261108-162657Z-200-dimensional-gram-cartan-certificate.md','I8-order3-20261108-163540Z-eleven-dimensional-single-gram-annihilator.md',
        'I8-order3-20261108-185110Z-nine-function-hook-certificate.md')]]
    inputs.update(f.resolve() for f in extra)
    with ZipFile(ZIP) as z:
        for name,h in members.items():assert sha256(z.read(name)).hexdigest()==h
    doc=dict(science={rel(f):dig(f) for f in sorted(files)},input_files={rel(f):dig(f) for f in sorted(inputs)},archive_members=members,
        runtime=dict(python=sys.version.split()[0],numpy=np.__version__,flint=importlib.import_module('flint').__version__))
    MAN.write_text(json.dumps(doc,sort_keys=True,indent=2)+'\n',encoding='utf-8')
def hashes():
    m=json.loads(MAN.read_bytes())
    for group in ('science','input_files'):
        for name,expected in m[group].items():
            p=(PROJ/name).resolve();assert p.is_relative_to(PROJ) and dig(p)==expected,(group,name)
    with ZipFile(ZIP) as z:
        for name,h in m['archive_members'].items():assert sha256(z.read(name)).hexdigest()==h
    return {k:len(m[k]) for k in ('science','input_files','archive_members')}
def checks():
    from B11_restore import det_mod
    from B11_contacts import charge,SLOTS,PAIRS
    c=read('B11-corrected-bound.json')
    for p in (1009,1013):
        high=read(f'B11-contacts-89801-{p}.json')
        with np.load(W/high['matrices']) as arr:
            for kind,slots in [('symmetric',SLOTS),('alternating',PAIRS),('scalar',[()])]:
                q=charge(slots);A=arr[kind]
                assert not np.any(A[:,q[:,None]!=q[None,:]]) and np.all(np.any(A,axis=(1,2)))
        h=read(f'B11-true-contacts-{p}.json')
        with np.load(W/h['matrices']) as a:
            for key,d in h['blocks'].items():
                M=a[key][d['rows']][:,d['columns']];v=det_mod(M,p)
                assert [len(M),v]==c['diagonal_blocks'][str(p)][key] and v
    low=read('B11-separator.json')
    rows=[[Q(c) for c in a] for a in low['lower_seed_rows']]
    ell=low['annihilator']
    assert all(sum(x*y for x,y in zip(ell,r))==0 for r in rows)
    for d in low['exact_witnesses'].values():
        v=sum(x*Q(y) for x,y in zip(ell,d['three_values']))
        assert v==Q(d['functional']) and v
        for p,k in d['residue'].items():assert qmod(v,int(p))==k['functional']
    with np.load(W/'B11-high-components.npz') as a:
        ix=[list(a['masks']).index(m) for m in low['three_masks']]
        assert not np.any((a['corrections'][:,ix]@ell)%1009)
    pub=read('B11-released-hook.json');a,b=pub['residue_all_columns'].values()
    assert len(a)==len(b)==204 and all(x or y for x,y in zip(a,b))
    for i,d in pub['exact_selected'].items():
        assert all(qmod(d['functional'],int(p))==v for p,v in d['residues'].items())
    for n in ('B11-later-exact.json','B11-later-physical.json','B11-published-degree-ten.json'):
        r=read(n);q=sum(c*Q(x) for c,x in zip(r['witness_coefficients'],r.get('witness_reads',r.get('individual_output_values'))))
        assert q and q==Q(r.get('exact_later_row',r.get('exact_row_value')))
    g=read('B11-homogeneity.json');assert int(g['example']['doubled'])==2**28*int(g['example']['undilated']) and g['nonzero_columns']==258
    assert low['independent_masks_checked_including_zeros']==1962
    assert read('B11-row-signs.json')['PBW_raw_coefficients']==222
    assert c['ambient_high']+c['ambient_angular_two']-c['rotation_on_high_zero_values']==c['simultaneous_leading_outputs_at_most']==1188
    assert c['remaining_leading_ceiling']==1188-c['joint_contact_rank_lower']==535 and 535+c['positive_raw_ceiling']==542
GENERATORS=[
    ('B11_rotation.py',),('B11_contacts.py','--prime','1009'),('B11_contacts.py','--prime','1013'),
    ('B11_hook_exact.py',),('B11_hook_components.py',),('B11_hook_reference.py',),('B11_physical_hook.py',),
    ('B11_restore.py',),('B11_separator.py',),('B11_later.py',),('B11_later_physical.py',),('B11_released_hook.py','--exact'),
    ('B11_published_later.py',),('B11_homogeneity.py',),('B11_legacy.py',),('B11_slice.py',),('B11_geometry.py',),
    ('B11_row_signs.py',),('B11_value_rank.py','prior'),('B11_value_rank.py','later'),
    ('B11_true_contacts.py','--prime','1009'),('B11_true_contacts.py','--prime','1013'),('B11_bound.py',)]
def exact_kinematic_replay():
    import B11_hook_exact as X
    from B11_physical_hook import shuffle
    for physical,name in [(False,'B11-hook-kinematic-89801-0.json'),(True,'B11-physical-hook-kinematic-0.json')]:
        ms,base,A=X.labels();orig=X.labels
        if physical:
            s=X.fmpq_mat(len(ms),len(ms))
            for i,m in enumerate(ms):s[i,i]=shuffle(m)
            X.labels=lambda:(ms,base,A*s)
        try:C,d=X.kinematic(89801,0)
        finally:X.labels=orig
        assert C==X.qt(read(name)['C'])
def main():
    if not __debug__:raise RuntimeError('The exact checks require Python assertions.')
    ap=argparse.ArgumentParser();ap.add_argument('--seal',action='store_true');ap.add_argument('--regenerate',action='store_true')
    a=ap.parse_args()
    if a.seal:seal()
    counts=hashes()
    if a.regenerate:
        exact_kinematic_replay()
        for args in GENERATORS:
            print('run',' '.join(args),flush=True)
            subprocess.run([sys.executable,'-B','-u',*args],cwd=W,check=True)
        hashes()
    checks()
    d=dict(authenticated=counts,manifest_sha256=dig(MAN),published_high_nonmembers=204,value_only_rank=1446,correctly_graded_combined_rank=653,
        upper_seven=542,full_generator_commands=len(GENERATORS),full_regeneration_this_run=a.regenerate,
        exact_kinematic_caches_rederived=a.regenerate)
    # A later quick invocation preserves a recorded byte-for-byte full replay.
    if a.regenerate or not RECEIPT.is_file():
        RECEIPT.write_text(json.dumps(d,indent=2)+'\n',encoding='utf-8')
    print(json.dumps(d),flush=True)
if __name__=='__main__':main()

