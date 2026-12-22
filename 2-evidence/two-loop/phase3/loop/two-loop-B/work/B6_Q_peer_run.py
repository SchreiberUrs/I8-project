"""Replay the rational 3111 contacts with exact native integers and per-root controls."""
import B6_Q_peer_fast as runner
from B6_Q_3111_batch import origin,simple,W,json,np,fmpq,sha256,save,perf_counter
from B6_Q_orbit_project import project
from B6_orbit_native import controls as native_controls
import sys

def fixture():
    from B6_exact_pull import af
    origin.project=project
    direct=af.shortlist(3,1,0)
    with simple():v=runner.evaluate(3,0,1,0,direct)
    old=json.loads((W/'B6-3321-rational-dual-0.json').read_bytes())['values']['3/1/0']['v']
    expected=np.vectorize(fmpq,otypes=[object])(old)
    assert np.any(expected) and np.array_equal(v,expected)
    print('All 36 independent exact 3321 fixture entries agree.',flush=True)

def run(jobs):
    target=json.loads((W/'B6-3111-all-flag0.json').read_bytes())
    files=['B6_Q_peer_run.py','B6_Q_peer_fast.py','B6_Q_native_run.py','B6_Q_orbit_project.py','B6_build_orbit_project.py','B6_Q_batch_project.py','B6_orbit_ir.py','B6_orbit_native.ll','B6_orbit_native.py','B6_orbit_native.dll','B6_simple_gauge.py','B6_Q_dual_contacts.py','B6-3111-all-flag0.json']
    path=W/'B6-3111-Q-native-peer-controls.json'
    ids={p:sha256((W/p).read_bytes()).hexdigest() for p in files}
    receipt=json.loads(path.read_bytes()) if path.exists() else dict(inputs=ids,checked={})
    assert receipt['inputs']==ids
    native_controls()
    import subprocess
    subprocess.run([sys.executable,'-B',str(W/'B6_Q_native_run.py'),'fixture'],cwd=W,check=True)
    origin.project=project
    original=runner.evaluate
    def evaluate(j,i,th,fi,direct):
        key=f'{j}/{th}/{i}';start=perf_counter()
        with simple():v=original(j,i,th,fi,direct)
        a=np.array(target['values'][key]['poly'])[:,:,[1,2,3,4,5,6,7,8,0]]
        result=np.vectorize(lambda y:int(y.p)%65537*pow(int(y.q)%65537,-1,65537)%65537,otypes=[int])(v)
        assert np.array_equal(result,a),(key,v,a)
        receipt['checked'][key]=round(perf_counter()-start,3);save(path,receipt)
        return v
    runner.evaluate=evaluate
    runner.run(0,'3111',jobs)
if __name__=='__main__':
    if sys.argv[1:]==['fixture']:fixture()
    else:run(list(map(int,sys.argv[1:])) or [4,3,5,6])



