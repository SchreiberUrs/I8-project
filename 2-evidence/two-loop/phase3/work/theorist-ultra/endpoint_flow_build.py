"""Build a private endpoint-charge counter from the pinned, read-only A22 source."""
from pathlib import Path
from hashlib import sha256
from subprocess import run
import os
ROOT=Path(__file__).resolve().parent
SRC=ROOT.parent.parent/'loop'/'two-loop-A'/'work'/'A0022Flow.cs'
def build():
    src=SRC.read_text(encoding='utf-8-sig')
    extra=(ROOT/'endpoint_loss_fragment.cs').read_text(encoding='utf-8-sig')
    def replace(a,b):
        nonlocal src
        assert src.count(a)==1,a
        src=src.replace(a,b)
    replace('    static long[][][] Paths(',extra+'\n    static long[][][] Paths(')
    replace('var p=new long[end-start][][];', 'var p=new long[end-start][][];')
    replace('p[a-start][cur-start][used]=sum;', 'Bucket(a,cur,used,src);p[a-start][cur-start][used]=sum;')
    replace('Setup(weights);var P=', 'if(k!=1||hp!=0||hm!=0)throw new Exception("one unmarked normal required");bins=new Dictionary<int,long[]>[2,5,5];Setup(weights);var P=')
    replace('long bare=P[1][1][full]', 'long unp=p,unf=f;long[] cut=TestEndpoints(C,G,p,f);long bare=P[1][1][full]')
    replace('return new[]{p/12,f/2,bare/2};','return new[]{p/12,f/2,bare/2,unp,unf,cut[0],cut[1],cut[2],cut[3],p/12-(cut[0]+cut[2]+11)/12,f/2-(cut[1]+cut[3]+1)/2,bare/2};')
    path=ROOT/'EndpointFlow.cs';path.write_text(src,encoding='utf-8')
    cs=Path(os.environ['SystemRoot'])/'Microsoft.NET'/'Framework64'/'v4.0.30319'/'csc.exe'
    env=os.environ.copy();env['TEMP']=env['TMP']=str(ROOT)
    run([str(cs),'/nologo','/optimize+','/checked+',f'/out:{ROOT/"EndpointFlow.exe"}',str(path)],cwd=ROOT,env=env,check=True)
    for p in (SRC,ROOT/'endpoint_loss_fragment.cs',Path(__file__),path):print(p.name,sha256(p.read_bytes()).hexdigest())
if __name__=='__main__':build()
