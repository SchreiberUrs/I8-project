"""Verify source hashes and recompute exact track-A soft certificates.
The default is exhaustive. --fast skips the two longer numerical-algebra jobs.
"""
from pathlib import Path
from hashlib import sha256
import json,subprocess,sys,os
from A0006_benchmark import controls
base=Path(__file__).resolve().parent
def exact(x):
    if isinstance(x,list):return [exact(v) for v in x]
    if isinstance(x,dict):return {k:exact(v) for k,v in x.items() if not k.endswith('_ns') and k!='peak_RSS_bytes'}
    return x
def main():
    controls();m=json.loads((base/'A0009-certificate.json').read_bytes())
    for path,expected in m['inputs'].items():
        p=Path(os.path.normpath(base/path))
        assert sha256(p.read_bytes()).hexdigest()==expected,path
    env=os.environ.copy()
    env.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',PYTHONDONTWRITEBYTECODE='1')
    done=[]
    for script,receipt in m['cases']:
        if '--fast' in sys.argv and script in ('localization','soft_geometry'):continue
        controls();p=subprocess.run([sys.executable,'-X','utf8','-B',str(base/('A0009_'+script+'.py'))],
            cwd=base,env=env,stdout=subprocess.PIPE,stderr=subprocess.PIPE)
        if p.returncode:raise RuntimeError(p.stderr.decode(errors='replace'))
        assert exact(json.loads(p.stdout))==exact(json.loads((base/receipt).read_bytes())),script
        done.append(script)
    return dict(inputs=len(m['inputs']),checked=done,status='passed')
if __name__=='__main__':print(json.dumps(main(),indent=2))
