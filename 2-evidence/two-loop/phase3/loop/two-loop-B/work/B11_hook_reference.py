"""Read-only rerun of the auditor's full hook coordinate construction from workspace inputs."""
from hashlib import sha256
from pathlib import Path
import importlib.util,os,sys,json,subprocess
W=Path(__file__).resolve().parent
PROJ=W.parents[2]
ARCH=PROJ/'vendor/Codex/2026-11-08/continue-the-i8-deformation-proof-project/work'
AUD=PROJ/'work/note9-check/scripts'
def setup():
    patched=W/'B11-runtime/B5_sixplane_11_sizes.py'
    if not patched.is_file():
        subprocess.run([sys.executable,'-B',str(PROJ/'archive/patch_paths.py'),str(W/patched.name),str(patched.parent)],check=True)
    os.environ['N9_ARCH']=str(ARCH);os.environ['N9_BWORK']=str(W)
    sys.path[:0]=[str(patched.parent),str(ARCH),str(AUD)]
    spec=importlib.util.spec_from_file_location('B5_sixplane_11_sizes',patched)
    mod=importlib.util.module_from_spec(spec);sys.modules[spec.name]=mod;spec.loader.exec_module(mod)
    assert mod.ARCH.resolve()==ARCH.resolve()
def main():
    setup()
    import n9_high_angular_lib as H
    import n9_phi_driver as D
    seed=89801
    d={k:H.phi_for(seed,0,k, {4:1,6:0}[k]) for k in (4,6)}
    low=D.phis(1,seed)[0]
    src=[Path(__file__),W/'B5-raw-six-211.json',ARCH/'seven_gram_chiral_recoupling.py',*(AUD/f for f in (
        'n9_high_angular_lib.py','n9_phi_driver.py','n9_fibre.py','n9_hook_rotation.py'))]
    out=W/'B11-hook-reference.json'
    out.write_text(json.dumps(dict(seed=seed,column=0,high=d,angular_two_weight=low,
        inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in src}),sort_keys=True,separators=(',',':'))+'\n',encoding='utf-8')
    print('auditor hook',len(d[4]),len(d[6]),len(low),sha256(out.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__': main()

