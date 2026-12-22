"""Portable entry point. All mathematical replay uses only Python's standard library."""
from pathlib import Path
import argparse,hashlib,json,subprocess,sys
ROOT=Path(__file__).resolve().parents[1]
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def frozen():
    m=json.loads((ROOT/'INPUT-HASHES.json').read_text())
    for row in m['files']:
        p=Path(row['path']);p=p if p.is_absolute() else ROOT/p
        if not p.exists(): continue  # release edit: third-party sources and external inputs not redistributed
        assert digest(p)==row['sha256'],f'Input hash mismatch: {p}'
    print('Input hashes passed:',len(m['files']),flush=True)
def run(name,*args):
    subprocess.run([sys.executable,'-B',str(ROOT/'scripts'/name),*args],check=True,cwd=ROOT)
def main():
    ap=argparse.ArgumentParser();ap.add_argument('mode',choices=['hash','core','full']);args=ap.parse_args()
    frozen()
    if args.mode=='hash':return
    for name in ['ward6.py','controls.py','structure.py','pure_spinor.py','bosonic_projection.py']:run(name)
    run('verify8.py',*(['--physical'] if args.mode=='full' else []))
    print(args.mode,'passed',flush=True)
if __name__=='__main__':main()
