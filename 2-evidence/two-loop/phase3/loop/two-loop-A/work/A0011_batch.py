"""A's seven coherent 3210 testers in B's batched integral source
contraction. Generic roots of the partly diagonal flag are included."""
from A0010_Q3210 import init as base_init,tester,W,FLAGS,shortlist,B as pole
import B6_Q_project as source
from B6_Q_orbit_project import project as batched
import B6_Q_one_contacts as one
from B6_simple_gauge import simple
from A0010_collision import BASE
from A0010_verify_matrix import read,controls
from fractions import Fraction as Q
from time import perf_counter
import json,sys
def init():
    base_init();one.probe=tester;source.project=batched
    FLAGS.append(BASE);return len(FLAGS)-1
def pick(j,th,i,fi,d):
    controls()
    with simple():out=one.evaluate(j,i,th,fi,d)[0]
    return [str(sum(Q(str(r[k])) for r in out)) for k in [8,*range(8)]]
def control(j,th,i):
    fi=init();k=f'{j}-{th}-{i}';z=read(W/'A0010-3210-collision-report-snapshot.json')
    row=z['values'][k];st=perf_counter();a=pick(j,th,i,fi,row['direction'])
    assert a==row['v'],(a,row['v'])
    return dict(collision_root=k,exact=a,seconds=round(perf_counter()-st,2))
if __name__=='__main__':print(json.dumps(control(*map(int,sys.argv[1:])),indent=2))
