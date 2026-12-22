"""Run byte-identical track-B programs from track A with bytecode disabled."""
from pathlib import Path
import subprocess,sys,json,hashlib,time
from A0006_benchmark import controls
def main():
    controls();d=Path(__file__).resolve().parent/'A0008_inputs';out=[]
    for n in ('B5_pure_cut_control.py','B5_ranktwo_merge.py','B5_merge_certificate.py'):
        controls();t=time.perf_counter();r=subprocess.run([sys.executable,'-X','utf8','-B',n],cwd=d,capture_output=True,text=True)
        if r.returncode:raise RuntimeError(r.stdout+'\n'+r.stderr)
        out.append(dict(script=n,stdout=r.stdout.splitlines(),elapsed=time.perf_counter()-t))
    assert any('MERGE 41 41 778' in s for s in out[1]['stdout'])
    print(json.dumps(dict(inputs={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(d.glob('*')) if p.is_file()},runs=out),indent=2))
if __name__=='__main__':main()
