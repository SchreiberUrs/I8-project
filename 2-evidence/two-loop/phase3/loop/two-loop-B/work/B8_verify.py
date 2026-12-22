"""Run all B8 exact receipts and match their pre-recorded outputs. All output stays under track B."""
from pathlib import Path
from hashlib import sha256
import subprocess,sys,json
W=Path(__file__).resolve().parent
CASES=[
 ('B8_nine_plane_d9.py','B8-nine-plane-d9.json','3d9b450adda4ef410cba9855207726f12ed495bf26a25913ff8776c2e26b0d18'),
 ('B8_nine_plane_check.py','B8-nine-plane-check.json','895c502ea7898528e0c46aefcf4ed77c09584f1621a1250308a88b5cf55ba3f3'),
 ('B8_longitudinal.py','B8-longitudinal.json','faa934ab65ac987ea1ebe3d26b832412121a100fa05e3804242b6da5d4665114'),
 ('B8_angular_gram.py','B8-angular-gram.json','0974b6cb1b363ee15a96a213c0262135974e66389f91ad0293d36ac63c42640b'),
 ('B8_plane_reconstruct.py','B8-plane-reconstruct.json','e19ebebe819070ba7059b8f4997e9167bde7f503436642763573d3fc7f640349'),
 ('B8_upper_cost.py','B8-upper-cost.json','a2949ca12d7fa3aa631187740c2660433e9e47d25ba3c147321744e2bd887db4'),
 ('B8_upper_replay.py','B8-upper-replay.json','359eb805810cc2854b084d4699610cb6e060135f9ec0803c02e371b804ff9cb5'),
 ('B8_relative_adjoint.py','B8-relative-adjoint.json','6176309a2e4c406d5e8eb326b2bdb73c2fbb514be82e6b863bcedb6a1210bae4')]
def sha(p):
    return sha256(p.read_bytes()).hexdigest()
def check_controls():
    if any((p/n).is_file() for p in (W.parent,W.parent.parent) for n in ('STOP','PAUSE')):
        raise SystemExit('Controller control file found')
def main():
    manifest={}
    for code,out,expected in CASES:
        check_controls()
        subprocess.run([sys.executable,'-B',str(W/code)],cwd=W,check=True)
        actual=sha(W/out)
        if actual!=expected:raise ValueError(f'Hash mismatch on {out}: {actual}')
        manifest[code]=sha(W/code);manifest[out]=actual
    manifest['B8_verify.py']=sha(Path(__file__))
    base=W.parents[3]/'I8'/'2-evidence/provenance/collab/certificates'
    for p in (base/'order3-diagnostics/ordinary-transfer/D9-ordinary-ten-wave.zip',
              base/'order3-centered-separation/order3-centered-separation.zip'):
        manifest[p.name]=sha(p)
    dest=W/'B8-manifest.json'
    dest.write_text(json.dumps(manifest,sort_keys=True,indent=2)+'\n')
    print('8 complete exact replays',sha(dest),flush=True)
if __name__=='__main__':
    main()
