"""Portable check of B4 (packaging agent, 22 Nov 2026). Runs loop/two-loop-B/work/replay_B4.certificate()
from the released tree (vendored archive modules in vendor/Codex, matrices included) and compares every
mathematical entry with B4-certificate.json. The input-hash table is compared by file name, since its keys
were absolute private paths (redacted) and six of its inputs are not released."""
import sys,json
from pathlib import Path
B=Path(__file__).resolve().parents[1]/'loop/two-loop-B/work'
sys.path.insert(0,str(B)); sys.path.insert(0,str(B.parents[2]/'vendor/Codex/2026-11-08/continue-the-i8-deformation-proof-project/work'))
import os; os.chdir(B)
import replay_B4 as R
obj=json.loads(json.dumps(R.certificate()))
ref=json.loads((B/'B4-certificate.json').read_bytes())
math_ok={k:(obj[k]==ref[k]) for k in ref if k!='input_sha256'}
name=lambda k: k.replace('\\','/').split('/')[-1]
ri={name(k):v for k,v in ref['input_sha256'].items()}; oi={name(k):v for k,v in obj['input_sha256'].items()}
same=[n for n in ri if oi.get(n)==ri[n]]; diff=[n for n in ri if n in oi and oi[n]!=ri[n]]; missing=[n for n in ri if n not in oi]
print(json.dumps(dict(math_entries_equal=math_ok,inputs_recorded=len(ri),inputs_hash_equal=len(same),inputs_hash_differs=diff,inputs_not_found=missing),indent=1))
print('PASS' if all(math_ok.values()) else 'FAIL', 'B4 mathematical content: four, five, six H1 dims, six-field image 83, first jet, seven-field stalk')
