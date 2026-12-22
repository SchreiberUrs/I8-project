"""Verify the additional second-circle design and binary-parent rank bound."""
from argparse import ArgumentParser
from importlib import import_module
import json
from pathlib import Path
from B14_replay import encoded,pin,validate_local_links

WORK=Path(__file__).resolve().parent
TRACK=WORK.parent
PROJECT=TRACK.parent.parent
MANIFEST=WORK/'B14-supplement-manifest.json'
BASE_HASH='ff2c12d8773f2b79305f499c4932fea4a988a62ab09c19fad89ae24a324550f8'
CHECKS={'second_circle':'second-circle','second_moments':'second-moments','second_price':'second-price',
        'binary_parents':'binary-parents','symmetric_parents':'symmetric-parents'}
DOCS=['B14-second-circle.md','B14-binary-parents.md']


def untimed(z):
    return {k:v for k,v in z.items() if k not in ('CPU_seconds','CPU_ns')}


def main():
    p=ArgumentParser()
    p.add_argument('--seal',action='store_true')
    p.add_argument('--all-character-orbits',action='store_true')
    a=p.parse_args()
    base=WORK/'B14-manifest.json'
    assert pin(base)[1]==BASE_HASH
    checked=0
    for module,receipt in CHECKS.items():
        result=json.loads((WORK/('B14-'+receipt+'.json')).read_bytes())
        if module=='second_circle' and not a.all_character_orbits:
            from B14_second_circle import orbits,single
            assert len(orbits())==result['Weyl_Galois_orbits'] and result['invariant_controls']==[1,5,4,4]
            single(orbits()[0][0],validate=True)
            assert result['all_primitive_coefficients']==sum(result['totals'].values())
        else:
            expected=import_module('B14_'+module).certificate()
            assert untimed(expected)==untimed(result),module
        checked+=1
    track=([WORK/f for f in DOCS]+[WORK/'B14_supplement_replay.py']+
           [WORK/('B14_'+k+'.py') for k in CHECKS]+[WORK/('B14-'+k+'.json') for k in CHECKS.values()]+
           [TRACK/'outbox'/f'NOTE-B-0014-{n}.md' for n in range(7,11)])
    aroot=PROJECT/'loop'/'two-loop-A'
    targets=[base,WORK/'B14_primary_spin.py',WORK/'B14_four_vacua.py',WORK/'B14_ward_blocks.py',
             WORK/'B14_price.py',WORK/'B14-price.json',WORK/'B14_replay.py',
             PROJECT/'work'/'two-loop-strategy'/'TWO-LOOP-PROOFS.md',
             aroot/'work'/'A0019-symmetric-vacuum.json',
             aroot/'work'/'A0019_symmetric_vacuum.py']+[aroot/'outbox'/f'NOTE-A-0019-{n}.md' for n in (14,15,16,17)]
    links=sum(validate_local_links(f) for f in track if f.suffix=='.md')
    entry={'base_manifest_SHA256':BASE_HASH,'track_files':{f.relative_to(TRACK).as_posix():pin(f) for f in track},
           'project_inputs':{f.relative_to(PROJECT).as_posix():pin(f) for f in targets},
           'verified_document_links':links,'default':'python -B B14_supplement_replay.py',
           'full':'python -B B14_supplement_replay.py --all-character-orbits'}
    if a.seal and not MANIFEST.exists():
        with MANIFEST.open('xb') as f:f.write(encoded(entry))
    assert json.loads(MANIFEST.read_bytes())==entry
    print(f'Verified {checked} supplement receipts, {len(track)} track artifacts, {len(targets)} pinned inputs, '
          f'{links} links and the original sealed manifest. Supplement SHA256 {pin(MANIFEST)[1]}.',flush=True)


if __name__=='__main__':main()
