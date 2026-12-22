"""Sequential Track E6 replay. Sources are streamed only in memory."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import platform
import subprocess
import sys
import urllib.request
import numpy as np

HERE=Path(__file__).resolve().parent
E=HERE.parent
ROOT=E.parent.parent
CHECKS=("E0006_b_audit.py","E0006_full_indices.py","E0006_marked.py","E0006_horizontal.py","E0006_forests.py")
SOURCES={"src/1212.5175v2":"CK b0,b1 and normalized pair alternation (2.30)-(2.31)",
         "pdf/1212.5175v2":"CK torsion, b requirement, square caveat and double boxes",
         "src/1412.5983v3":"independent Karlsson b0,b1 (4.4a) including both N currents",
         "pdf/1412.5983v3":"Karlsson first check of nilpotence and UV placement",
         "src/1001.0112v1":"canonical RMR and T identity, (3.3)-(3.6), (A.6), Appendix B",
         "pdf/1001.0112v1":"canonical BV cubic and local source",
         "pdf/2305.19898v1":"physical Harnad-Shnider three-form wave, (4.30)"}
CERT=HERE/"E0006-certificate.json"
MANIFEST=HERE/"E0006-inputs.json"

def digest(b): return hashlib.sha256(b).hexdigest()
def encode(x): return (json.dumps(x,indent=2,ensure_ascii=False,sort_keys=True)+"\n").encode()
def hashes(paths): return {p.relative_to(ROOT).as_posix():digest(p.read_bytes()) for p in paths}

def online():
    ans={}
    for path,scope in SOURCES.items():
        url='https://arxiv.org/'+path
        with urllib.request.urlopen(url,timeout=30) as res:
            sha=hashlib.sha256();header=res.read(5);n=len(header);sha.update(header)
            assert header==b'%PDF-' if path.startswith('pdf/') else header[:2]==bytes([31,139])
            for chunk in iter(lambda:res.read(65536),b''):
                sha.update(chunk);n+=len(chunk)
        ans[path]=dict(url=url,sha256=sha.hexdigest(),bytes=n,scope=scope)
    return ans

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--capture',action='store_true')
    p.add_argument('--online',action='store_true')
    opt=p.parse_args()
    run={}
    for name in CHECKS:
        r=subprocess.run([sys.executable,'-B',str(HERE/name)],cwd=HERE,text=True,capture_output=True)
        if r.returncode: raise RuntimeError(name+"\n"+r.stderr)
        run[name]=json.loads(r.stdout)
    codes=hashes([HERE/n for n in CHECKS]+[Path(__file__).resolve()])
    if opt.capture:
        if CERT.exists() or MANIFEST.exists(): raise RuntimeError('Existing receipt.')
        ctx=[E/'inbox/INSTR-E-0006.md',E/'outbox/REPORT-E-0005.md',HERE/'E0005-inputs.json',
             ROOT/'loop/two-loop-C/outbox/REPORT-C-0005.md',ROOT/'loop/two-loop-C/outbox/REPORT-C-0006.md',
             ROOT/'work/fable/ck-measure/fable-ck-measure/REPORT-ck-measure.md',
             ROOT/'work/paper3/src/sec-equation.tex']
        ctx+=sorted((E/'outbox').glob('NOTE-E-0006-*.md'))
        result=encode(run)
        meta=dict(schema=1,certificate_sha256=digest(result),computational_inputs=codes,
                  comparison_texts_at_capture=hashes(ctx),versioned_primary_inputs=online(),
                  runtime_at_capture=dict(python=platform.python_version(),numpy=np.__version__),
                  audit_imports="E0006_b_audit.py has no project imports")
        for path,body in [(CERT,result),(MANIFEST,encode(meta))]:
            stage=path.with_suffix('.pending')
            with stage.open('xb') as f: f.write(body)
            os.replace(stage,path)
    rec=json.loads(MANIFEST.read_bytes())
    assert json.loads(CERT.read_bytes())==run and digest(CERT.read_bytes())==rec['certificate_sha256']
    assert codes==rec['computational_inputs']
    if opt.online: assert online()==rec['versioned_primary_inputs']
    print(json.dumps(dict(replay='passed',exact_programs=len(run),computational_inputs=len(codes),
                          versioned_primary_inputs=len(SOURCES),online_recheck=opt.online,
                          certificate_sha256=rec['certificate_sha256'],manifest_sha256=digest(MANIFEST.read_bytes()))))

if __name__=='__main__':
    main()
