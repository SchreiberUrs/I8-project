"""Build the independent single-normal, two-endpoint charge-feasibility counter."""
from pathlib import Path
from hashlib import sha256
from subprocess import run
import os
ROOT=Path(__file__).resolve().parent
SRC=ROOT.parent.parent/'loop'/'two-loop-A'/'work'/'A0022Flow.cs'
def build():
    src=SRC.read_text(encoding='utf-8-sig')
    extra=(ROOT/'joint_flow_fragment.cs').read_text(encoding='utf-8-sig')
    def replace(a,b):
        nonlocal src
        assert src.count(a)==1,a
        src=src.replace(a,b)
    replace('    static long[][][] Paths(',extra+'\n    static long[][][] Paths(')
    replace('Setup(weights);var P=', 'if(k!=1||hp!=0||hm!=0)throw new Exception("one unmarked normal required");Setup(weights);var P=')
    replace('long bare=P[1][1][full]', 'long unp=p,unf=f;long[] cut=JointCuts(C,G,P,F,p,f);long bare=P[1][1][full]')
    replace('return new[]{p/12,f/2,bare/2};','return new[]{p/12,f/2,bare/2,unp,unf,cut[0],cut[1],cut[2],cut[3],p/12-(cut[0]-cut[2]+11)/12,f/2-(cut[1]-cut[3]+1)/2,bare/2};')
    path=ROOT/'JointFlow.cs';path.write_text(src,encoding='utf-8')
    cs=Path(os.environ['SystemRoot'])/'Microsoft.NET'/'Framework64'/'v4.0.30319'/'csc.exe'
    env=os.environ.copy();env['TEMP']=env['TMP']=str(ROOT)
    run([str(cs),'/nologo','/optimize+','/checked+',f'/out:{ROOT/"JointFlow.exe"}',str(path)],cwd=ROOT,env=env,check=True)
    for p in (SRC,ROOT/'joint_flow_fragment.cs',Path(__file__),path):print(p.name,sha256(p.read_bytes()).hexdigest())
if __name__=='__main__':build()
