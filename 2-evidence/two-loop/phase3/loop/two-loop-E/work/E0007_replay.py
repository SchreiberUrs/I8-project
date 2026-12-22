"""Sequential E7 replay and source verification. Third-party payloads stay in memory."""
import argparse
import ast
import hashlib
import json
import os
from pathlib import Path
import platform
import subprocess
import sys
import numpy as np
from E0007_primary import fetch

HERE=Path(__file__).resolve().parent
E=HERE.parent
BASE=E.parent.parent
CHECKS=['E0007_karlsson.py','E0007_c3.py','E0007_quartic_source.py',
        'E0007_quartic_vertex.py','E0007_quartic_graphs.py','E0007_quartic_forests.py']
INDICES=['E0007-corpus.json','E0007-extra-sources.json','E0007-tex-index.json']
CERT=HERE/'E0007-certificate.json'
META=HERE/'E0007-inputs.json'

def sha(x):return hashlib.sha256(x).hexdigest()
def encode(x):return (json.dumps(x,sort_keys=True,indent=2,ensure_ascii=True)+'\n').encode()
def hashes(files):return {p.relative_to(BASE).as_posix():sha(p.read_bytes()) for p in sorted(set(files))}
def computation_files():
    pending=list(HERE.glob('E0007_*.py'))
    fixtures=HERE/'E0003_inputs'
    pending+=list(fixtures.glob('*.py'))
    used=set()
    while pending:
        p=pending.pop()
        if p in used:continue
        used.add(p)
        tree=ast.parse(p.read_bytes())
        for v in ast.walk(tree):
            modules=[]
            if isinstance(v,ast.ImportFrom) and v.module:modules=[v.module]
            if isinstance(v,ast.Import):modules=[n.name for n in v.names]
            for module in modules:
                for root in (HERE,fixtures):
                    path=root/(module.split('.')[0]+'.py')
                    if path.exists() and path not in used:pending.append(path)
    # Includes the exact fixture read through the earlier AST kinematic loader.
    return used|set(fixtures.glob('*.json'))|{HERE/x for x in INDICES}
def context_files():
    names=[E/'inbox/INSTR-E-0007.md',E.parent/'PROTOCOL.md',
           BASE/'work/fable/ck-smoothing/fable-ck-smoothing/REPORT-ck-smoothing.md',
           BASE/'work/paper3/src/sec-equation.tex']
    names+=[E/f'outbox/REPORT-E-{i:04d}.md' for i in (1,2,4,5,6)]
    names+=list((E/'outbox').glob('NOTE-E-0007-*.md'))
    return names
def sources():
    core,extra,tex=(json.loads((HERE/n).read_bytes()) for n in INDICES)
    return (list(core['primary_sources'].values())+list(extra['additional_sources'].values()),list(tex.values()))
def run():
    vals={}
    for name in CHECKS:
        res=subprocess.run([sys.executable,'-B',str(HERE/name)],cwd=HERE,capture_output=True,text=True)
        if res.returncode:raise RuntimeError(name+'\n'+res.stderr)
        vals[name]=json.loads(res.stdout)
    return vals
def write_once(path,body):
    stage=path.with_suffix('.pending')
    with stage.open('xb') as f:f.write(body)
    os.replace(stage,path)
def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--capture',action='store_true');p.add_argument('--online',action='store_true');a=p.parse_args()
    if a.capture and (CERT.exists() or META.exists()):raise RuntimeError('Frozen evidence already exists.')
    value=run();codes=hashes(computation_files());primary,archives=sources()
    assert len({v['url'] for v in primary})==45 and len({v['url'] for v in archives})==18
    check=json.loads((HERE/'E0007-extra-sources.json').read_bytes())
    assert check['parent_sha256']==sha((HERE/INDICES[0]).read_bytes())
    if a.capture:
        body=encode(value);ctx=hashes(context_files())
        assert ctx['work/fable/ck-smoothing/fable-ck-smoothing/REPORT-ck-smoothing.md']=='deda42a0cfad1340ac91605d0d68f7f5628cd76612fab94edb6810e99260653e'
        meta=dict(schema=1,certificate_sha256=sha(body),computational_inputs=codes,comparison_texts_at_capture=ctx,
                  primary_pdf_documents=len(primary),primary_tex_archives=len(archives),versioned_indices=INDICES,
                  runtime_at_capture=dict(python=platform.python_version(),numpy=np.__version__))
        write_once(CERT,body);write_once(META,encode(meta))
    meta=json.loads(META.read_bytes())
    assert json.loads(CERT.read_bytes())==value and sha(CERT.read_bytes())==meta['certificate_sha256']
    assert meta['computational_inputs']==codes
    drift=[n for n,h in meta['comparison_texts_at_capture'].items() if not (BASE/n).is_file() or sha((BASE/n).read_bytes())!=h]
    verified=0
    if a.online:
        for row in primary+archives:
            assert sha(fetch(row['url']))==row['sha256'],row['url']
            verified+=1
    print(json.dumps(dict(replay='passed',exact_programs=len(CHECKS),computational_inputs=len(codes),
        pdf_sources=len(primary),tex_archives=len(archives),online_verified=verified,context_drift=drift,
        certificate_sha256=meta['certificate_sha256'],manifest_sha256=sha(META.read_bytes()))))
if __name__=='__main__':main()
