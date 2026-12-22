"""Replay B14 within the track. The default checks integer proofs, input pins and priced fixtures."""
import argparse
from hashlib import sha256
from importlib import import_module
import json
from pathlib import Path
import re

WORK=Path(__file__).resolve().parent
TRACK=WORK.parent
ROOT=TRACK.parent.parent
MANIFEST=WORK/'B14-manifest.json'
MODULES={
    'source-bubble':'source_bubble','ward-blocks':'ward_blocks','sphere-check':'sphere_check',
    'hard-sources':'hard_sources','susy-source':'susy_source','ordinary-chart':'ordinary_chart',
    'four-vacua':'four_vacua','coordinates':'coordinates'}
PROOFS=('B14-input.md','B14-premises.md','B14-calibration.md','B14-poles-and-price.md')
INPUTS=('loop/PROTOCOL.md','loop/two-loop-B/inbox/INSTR-B-0014.md',
        'loop/two-loop-B/outbox/REPORT-B-0009.md','loop/two-loop-B/outbox/REPORT-B-0013.md',
        'loop/two-loop-B/work/B13-cut-and-radion.md','loop/two-loop-B/work/B13-manifest.json',
        'work/two-loop-strategy/TWO-LOOP-PROOFS.md','work/audit-two-loop-strategy/AUDIT-two-loop-strategy.md',
        'work/audit-paper3-g1/AUDIT-paper3-g1.md','loop/two-loop-A/outbox/NOTE-A-0012-15.md',
        'loop/two-loop-A/outbox/NOTE-A-0012-16.md')
EXTRAS=('B14-source-timing.json','B14-price.json','B14-primary-spin.json','B14-forecast.json','B14-reference-pins.json')


def read(path):
    return json.loads(path.read_bytes())


def pin(path):
    raw=path.read_bytes()
    return [len(raw),sha256(raw).hexdigest()]


def encoded(v):
    return (json.dumps(v,sort_keys=True,indent=2,ensure_ascii=True)+'\n').encode()


def price_core(z):
    return {"rational_rank_controls":z['rational_rank_controls'],"additional_join_counts":z['additional_join_counts'],
            "classical_dense_fourteen_point_KLT":z['classical_dense_fourteen_point_KLT'],
            "subset_kernels":[{k:v for k,v in r.items() if k!='CPU_ns'} for r in z['subset_kernels']],
            "dense_products":[(r['dimension'],r['output_SHA256']) for r in z['tensor_payload_benchmarks']]}


def validate_local_links(path):
    links=re.findall(r'\[[^\]\n]+\]\(([^)\n]+)\)',path.read_text(encoding='utf-8-sig'))
    checked=0
    for url in links:
        if url.startswith(('https://','http://','#')):continue
        if not (path.parent/url.split('#')[0]).is_file():
            raise FileNotFoundError(f'{path.name}: {url}')
        checked+=1
    return checked


def main():
    p=argparse.ArgumentParser()
    p.add_argument('--seal',action='store_true')
    p.add_argument('--all-character-orbits',action='store_true')
    p.add_argument('--online',action='store_true')
    args=p.parse_args()
    import B14_price as price
    import B14_primary_spin as spin
    exact_paths=[]
    for k,name in MODULES.items():
        value=import_module('B14_'+name).certificate()
        value.pop('CPU_seconds_observed',None)
        dest=WORK/('B14-'+k+'.json')
        assert value==read(dest),dest
        exact_paths.append(dest)
    bench=read(WORK/'B14-price.json')
    assert price_core(bench)==price_core(price.certificate())
    assert all(r['CPU_ns_per_product']>0 for r in bench['tensor_payload_benchmarks'])
    paths=sorted((WORK/'B14-spin-checkpoints').glob('part-*.json'))
    parts=[read(v) for v in paths]
    merged=spin.final(parts)
    old=read(WORK/'B14-primary-spin.json')
    assert merged==old
    for j,z in enumerate(parts):
        if args.all_character_orbits or j in (0,17,len(parts)-1):
            test=spin.counts(z['start'],z['end'])
            assert all(test[k]==z[k] for k in ('sums','controls','orbit_count','start','end','exact_packing_bits'))
    assert price.forecast(old,bench)==read(WORK/'B14-forecast.json')
    for det in bench['rational_rank_controls']:
        name='A0019-'+det['family']+'-'+str(det['prime'])+'.npz'
        assert pin(ROOT/'loop'/'two-loop-A'/'work'/name)[1]==det['input_SHA256']
    if args.online:
        from B13_replay import reference_stream
        for u,v in read(WORK/'B14-reference-pins.json').items():
            assert reference_stream(u)==v
    nlinks=sum(validate_local_links(WORK/k) for k in PROOFS)
    files=[WORK/('B14_'+v+'.py') for v in MODULES.values()]
    files.extend(WORK/v for v in (*PROOFS,'B14_price.py','B14_primary_spin.py','B14_replay.py',*EXTRAS))
    files.extend(exact_paths)
    if args.seal:
        if MANIFEST.exists():raise RuntimeError('already sealed')
        referenced=list(INPUTS)
        for v in sorted((ROOT/'loop'/'two-loop-A'/'outbox').glob('NOTE-A-0019-*.md')):
            referenced.append(v.relative_to(ROOT).as_posix())
        for v in sorted((TRACK/'outbox').glob('NOTE-B-0014-*.md')):
            referenced.append(v.relative_to(ROOT).as_posix())
        for v in bench['rational_rank_controls']:
            referenced.append('loop/two-loop-A/work/A0019-'+v['family']+'-'+str(v['prime'])+'.npz')
        source={k.name:pin(k) for k in files}
        record={"schema":"I8 B14, version 1","track_files":source,"project_inputs":{k:pin(ROOT/k) for k in referenced},
                "archived_character_shards":{k.name:pin(k) for k in paths},
                "reference_PDF_size_SHA256_no_copies":read(WORK/'B14-reference-pins.json'),
                "default_replay":"python -B B14_replay.py","full_character_check":"python -B B14_replay.py --all-character-orbits",
                "online_reference_check":"python -B B14_replay.py --online"}
        with MANIFEST.open('xb') as f:f.write(encoded(record))
    record=read(MANIFEST)
    assert record['track_files']=={k.name:pin(k) for k in files}
    assert record['archived_character_shards']=={k.name:pin(k) for k in paths}
    for k,both in record['project_inputs'].items():
        assert pin(ROOT/k)==both,k
    print(f"Verified {len(MODULES)} exact component/count receipts, all {len(parts)} character shards, "
          f"{len(record['track_files'])} track artifacts, {len(record['project_inputs'])} input pins, "
          f"{nlinks} local proof links, four rank minors and all cost identities. Manifest SHA256 {pin(MANIFEST)[1]}.")
    if args.all_character_orbits: print(f"Recomputed every one of {old['Weyl_Galois_orbits']} exact Weyl/Galois orbits.")


if __name__=='__main__':
    main()

