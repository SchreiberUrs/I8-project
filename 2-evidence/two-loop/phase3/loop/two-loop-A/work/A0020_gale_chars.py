"""Compile and run the requested uniform-weight symmetric-group characters."""
from hashlib import sha256
from pathlib import Path
import json,os,subprocess,sys
from time import perf_counter
from A0013_angular_transfer import controls
ROOT=Path(__file__).resolve().parent
def mask(n,sh):return sum(1<<(a+n-2-i) for i,a in enumerate(sh[:-1]))
def main():
    st=perf_counter();controls()
    csc=Path(os.environ['SystemRoot'])/'Microsoft.NET/Framework64/v4.0.30319/csc.exe'
    child=dict(os.environ,TEMP=str(ROOT),TMP=str(ROOT));target=ROOT/'A0020Crossing.exe'
    subprocess.run([str(csc),'/nologo','/optimize+','/out:'+str(target),'A0020Crossing.cs'],cwd=ROOT,env=child,check=True,stdout=subprocess.PIPE)
    group='defect' if 'defect' in sys.argv else 'gale'
    shapes=json.loads((ROOT/f'A0020-{group}-shapes.json').read_bytes())['shapes']
    txt=''.join(f'{n} {m} {mask(n,sh)}\n' for n,m,sh in shapes)
    ret=subprocess.run([str(target),'gale'],input=txt,text=True,stdout=subprocess.PIPE,env=child,cwd=ROOT.parent,check=True)
    groups={}
    for line in ret.stdout.splitlines():
        n,m,sig,k,v=line.split();groups.setdefault((int(n),int(m),int(k)),{})[sig]=int(v)
    assert all(int('1'*n) and '1'*n in groups[n,m,mask(n,sh)] for n,m,sh in shapes)
    print(json.dumps(dict(shapes=[[n,m,sh,groups[n,m,mask(n,sh)]] for n,m,sh in shapes],
        integer_characters=sum(map(len,groups.values())),seconds=perf_counter()-st),indent=2))
if __name__=='__main__':main()
