"""Replay all rational 3111 contacts with cached partial convolutions and complementary modular controls."""
import B6_Q_fast_run as runner
import B6_Q_project as origin
from B6_Q_sparse_project import project
from B6_simple_gauge import simple
from B6_exact_pull import W,json,np,fmpq,sha256
from B6_io import save
from time import perf_counter
from contextlib import nullcontext
import sys

def main(jobs):
    target=json.loads((W/'B6-3111-all-flag0.json').read_bytes())
    files=['B6_Q_3111_run.py','B6_Q_sparse_project.py','B6_simple_gauge.py','B6_Q_dual_contacts.py','B6-3111-all-flag0.json']
    path=W/'B6-3111-Q-contact-controls.json'
    ids={p:sha256((W/p).read_bytes()).hexdigest() for p in files}
    receipt=json.loads(path.read_bytes()) if path.exists() else dict(inputs=ids,checked={})
    assert receipt['inputs']==ids
    original=runner.evaluate;origin.project=project
    def evaluate(j,i,th,fi,direct):
        key=f'{j}/{th}/{i}';st=perf_counter()
        with simple():v=original(j,i,th,fi,direct)
        a=np.array(target['values'][key]['poly'])[:,:,[1,2,3,4,5,6,7,8,0]]
        res=np.vectorize(lambda y:int(y.p)%65537*pow(int(y.q)%65537,-1,65537)%65537,otypes=[int])(v)
        assert np.array_equal(res,a),(key,v,a)
        receipt['checked'][key]=round(perf_counter()-st,3);save(path,receipt)
        return v
    runner.evaluate=evaluate
    runner.run(0,'3111',jobs)
if __name__=='__main__':main(list(map(int,sys.argv[1:])) or [4,3,5,6])

