"""Read-only replay for REPORT-A-0005. Normal execution has no network calls."""
from hashlib import sha256
from pathlib import Path
import argparse
import json
import subprocess
import sys

ROOT=Path(__file__).resolve().parents[1]
WORK=ROOT/'work'
CASES=('free','form_inverse','projected_wick','reducible_sources','open_vertices',
       'source_sewing','form_theta','form_nested','marked_cs','einstein_tree',
       'five_tree','seven_cut','nonplanar_cut','spin_sewing','triple_cut',
       'triple_identity','cut_to_pole','pilot')

def check_controls():
    if any((p/v).exists() for p in (ROOT,ROOT.parent) for v in ('STOP','PAUSE')):
        raise SystemExit('Control file present')

def receipt(case):
    return 'A0005-'+case.replace('_','-')+'.json'

def local_inputs():
    paths=['../PROTOCOL.md','inbox/INSTR-A-0005.md','outbox/REPORT-A-0004.md',
           '../two-loop-B/outbox/REPORT-B-0003.md','../two-loop-B/outbox/REPORT-B-0004.md',
           '../two-loop-B/outbox/NOTE-B-0004-4.md','../two-loop-B/work/B4-seven-longitudinal.md',
           '../two-loop-B/work/B3-certificate.json','../two-loop-B/work/B4-certificate.json']
    paths+=['outbox/NOTE-A-0005-'+str(i)+'.md' for i in range(1,4)]
    paths+=['work/'+name for name in (
        'A0004_vacuum.py','A0004_tensor.py','A0004_double_box.py','A0004_sources.py',
        'physical_gravitino_cut.py','gravity_cubic_cost.py','A0005_sources.py',
        'A0005-sources.json','A0005-rules.md','A0005-cuts.md','replay_A0005.py')]
    for case in CASES:
        paths+=['work/A0005_'+case+'.py','work/'+receipt(case)]
    return {name:sha256((ROOT/name).read_bytes()).hexdigest() for name in sorted(paths)}

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--manifest',action='store_true',help='print the input manifest to stdout')
    parser.add_argument('--hash-only',action='store_true',help='verify every receipt and input hash without recomputing')
    args=parser.parse_args()
    check_controls()
    manifest={'sha256':local_inputs(),'arithmetic_cases':list(CASES),
              'source_pdf_receipts':json.loads((WORK/'A0005-sources.json').read_text(encoding='utf-8-sig'))}
    if args.manifest:
        print(json.dumps(manifest,indent=2));return
    assert manifest==json.loads((WORK/'A0005-certificate.json').read_text(encoding='utf-8-sig'))
    print(f'PASS {len(manifest["sha256"])} local input and receipt hashes',flush=True)
    if args.hash_only: return
    for case in CASES:
        check_controls()
        result=subprocess.run([sys.executable,'-X','utf8','-B',str(WORK/('A0005_'+case+'.py'))],
                              cwd=WORK,stdout=subprocess.PIPE,check=True)
        expected=json.loads((WORK/receipt(case)).read_text(encoding='utf-8-sig'))
        assert json.loads(result.stdout)==expected,case
        print('PASS',case,flush=True)
    print(f'PASS all {len(CASES)} arithmetic replays',flush=True)

if __name__=='__main__':
    main()
