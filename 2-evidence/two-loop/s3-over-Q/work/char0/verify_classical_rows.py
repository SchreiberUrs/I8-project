"""Audit every exact signed row against archived P and each of the two stored modular pieces."""
from fractions import Fraction as F
from pathlib import Path
from math import lcm
import json,hashlib
from classical_cochains import AREA,WORK,RUN,guard,save,sha

def main():
    guard()
    refpath=WORK/'audit-twisted/replay/d9/d9-mixed-result.json'
    p=list(map(F,json.loads(refpath.read_text())['physical_rows']))
    mpath=WORK/'strategy/agent-B/stages/pi1/third-order-source-262.json'
    m=json.loads(mpath.read_text());cp=m['prime']
    assert cp==2147483629 and len(p)==262
    modular={r[0]:r for r in m['rows']}
    assert len(m['rows'])==len(modular)==262
    pth=[RUN/'pilot.json']+sorted(RUN.glob('rows-*-*.json'))
    records=[json.loads(f.read_text()) for f in pth]
    rows=sorted((r for d in records for r in d['rows']),key=lambda x:x['row'])
    assert [r['row'] for r in rows]==list(range(262))
    red=lambda v:v.numerator*pow(v.denominator,-1,cp)%cp
    for i,r in enumerate(rows):
        s=list(map(F,r['orientations']));a=[[F(t) for t in vals] for vals in r['parts']]
        assert s==[sum(vals) for vals in a] and s==[-4*p[i],4*p[i]]
        assert (s[1]-s[0])/8==p[i] and a==[[-2*p[i]]*2,[2*p[i]]*2]
        modrow=modular[i]
        assert modrow[1:4]==[red(p[i]),red(s[0]),red(s[1])]
        assert modrow[4:]==[[red(a[o][term]) for o in (0,1)] for term in (0,1)]
    shift_pass=sum(all(F(x)==k*p[(i+1)%262] for x,k in zip(r['orientations'],(-4,4))) for i,r in enumerate(rows))
    assert shift_pass==0
    output=dict(description='Exact independent twisted finite sewing on all 262 private parent frames. Parts per orientation are B(c5,c7) then B(c7,c5).',
       rows=rows,coverage=262,all_two_orientation_identities=True,all_signed_identities=True,all_four_term_identities=True,
       modulo_previous_prime_rows=262,shifted_row_control_passes=shift_pass,release_column_lcm=lcm(*(x.denominator for x in p)),
       cores=1,niceness=19,cpu_seconds=sum(d['cpu_seconds'] for d in records),
       batch_cpu_with_setup_excluding_pilot_setup=sum(d.get('including_setup_cpu_seconds',d['cpu_seconds']) for d in records),
       seven_calls={b:sum(d['calls'][b] for d in records) for b in ('5','7')},
       bigint_fallbacks={b:sum(d['bigint_fallbacks'][b] for d in records) for b in ('5','7')},
       inputs={str(f.relative_to(WORK)):sha(f.read_bytes()) for f in [refpath,mpath,AREA/'outbox/CLASSICAL-COCHAINS.json',WORK/'strategy/agent-B/stages/package-v1.1/released_tests.npy']})
    save(AREA/'outbox/CLASSICAL-ROWS.json',output)
    print({k:v for k,v in output.items() if k not in ('rows','description','inputs')})
if __name__=='__main__':main()
