"""Auditor driver: regenerate all 54 rational 3330 contact attachments and 540 inner partitions
with the archived evaluator (A0010_Qcontact.runone, A0010_Qpoles.pick), compare with the stored
receipts, and save the fresh values.  Mirrors A0010_Q3330.cold() with progress logging."""
import sys, json, time
from pathlib import Path
W = Path.home()/'sbx/loop/two-loop-A/work'; sys.path.insert(0, str(W))
import os; os.chdir(W)
from A0010_verify_matrix import read, controls
from A0010_Qcontact import runone
from A0010_chart import install
from A0010_flags import shortlist
from A0010_Qpoles import pick, B
install(); B.cut.alpha = {3: 3, 4: 0, 5: 0, 6: 0}
c = read(W/'A0010-3330-rational-contacts-0.json')['values']; p = read(W/'A0010-3330-rational-poles-0.json')['values']
outp = Path.home()/'sbx/cold3330-fresh.json'
fresh = json.loads(outp.read_text()) if outp.exists() else {}
keys = sorted(c)
if len(sys.argv) > 1: keys = keys[:int(sys.argv[1])]
for k in keys:
    if k in fresh: continue
    j, th, i = map(int, k.split('-')); t0 = time.time()
    z = runone(j, i, th, 0); t1 = time.time()
    out = pick(j, i, th, 0, shortlist(j, th, 0)); t2 = time.time()
    fresh[k] = dict(values=z['values'], rational_orbits=z['rational_orbits'], parts=list(map(str, out)),
                    contact_match=(z['values'] == c[k]['values'] and z['rational_orbits'] == c[k]['rational_orbits']),
                    parts_match=(list(map(str, out)) == p[k]['parts']), sec=[round(t1-t0, 2), round(t2-t1, 2)])
    outp.write_text(json.dumps(fresh)); print(k, fresh[k]['contact_match'], fresh[k]['parts_match'], fresh[k]['sec'], flush=True)
print('DONE', len(fresh), all(v['contact_match'] and v['parts_match'] for v in fresh.values()))
