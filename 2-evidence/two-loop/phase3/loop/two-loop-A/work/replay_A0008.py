"""Read-only independent track-A audit replay. Use -B and --full for all runs."""
from pathlib import Path
from hashlib import sha256
import sys,json,subprocess,os
sys.dont_write_bytecode=True
from A0006_benchmark import controls
base=Path(__file__).resolve().parent
def stable(a):
    if isinstance(a,list):return [stable(x) for x in a]
    if isinstance(a,dict):return {k:stable(v) for k,v in a.items() if k not in ('elapsed','wall_s','peak_RSS_bytes') and not k.endswith('_ns')}
    return a
def main():
    controls();M=json.loads((base/'A0008-certificate.json').read_bytes())
    for k,h in M['inputs'].items():
        p=Path(os.path.normpath(base/k));assert sha256(p.read_bytes()).hexdigest()==h,k
    checked=[]
    for name,receipt in M['cases']:
        if '--fast' in sys.argv and name in ('merge','cost','replay_b'):continue
        if name=='replay_b' and '--full' not in sys.argv:continue
        controls();proc=subprocess.run([sys.executable,'-X','utf8','-B',str(base/('A0008_'+name+'.py'))],
                                   cwd=base,stdout=subprocess.PIPE,stderr=subprocess.PIPE)
        if proc.returncode:raise RuntimeError(proc.stderr.decode(errors='replace'))
        assert stable(json.loads(proc.stdout))==stable(json.loads((base/receipt).read_bytes())),name
        checked.append(name)
    print(json.dumps(dict(hashes=len(M['inputs']),exact_cases=checked,status='passed')))
if __name__=='__main__':main()
