"""Replay the component-only SYM extremal calculation; Python standard library."""
from pathlib import Path
import subprocess,sys,json,hashlib
ROOT=Path(__file__).resolve().parent
CORE=['symbols.py','spaces.py','census.py']
PHYSICAL=['component.py','cubic_control.py','component_controls.py','regularity.py','soft_chart.py']
def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def main():
 mode=sys.argv[1] if len(sys.argv)>1 else 'cold'
 if mode not in ('core','physical','cold'):raise SystemExit('usage: python -B replay.py [core|physical|cold]')
 manifest=json.loads((ROOT/'certificates.json').read_text())
 for rel,expected in manifest['scripts'].items():
  assert sha(ROOT/rel)==expected,('script hash differs',rel)
 scripts=CORE if mode=='core' else PHYSICAL if mode=='physical' else CORE+PHYSICAL
 for name in scripts:
  print('REPLAY',name,flush=True)
  subprocess.run([sys.executable,'-B',str(ROOT/'scripts'/name)],cwd=ROOT,check=True)
 for rel,expected in manifest['results'].items():
  assert sha(ROOT/rel)==expected,('receipt hash differs',rel)
 s=json.loads((ROOT/'results/spaces.json').read_text())
 assert (s['upper_cyclic'],s['attachment_rank'],s['separator_dimension'])==(2,2,24)
 assert not any(s['lower_source']) and not any(s['separator_source_pairings'])
 print('PASS:',mode,'-- upper2, attachment rank2, annihilator24; projected source0; no separator')
if __name__=='__main__':main()

