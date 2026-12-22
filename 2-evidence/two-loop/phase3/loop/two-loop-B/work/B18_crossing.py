"""Recompute permutation characters with the independent Newton and rim-hook engine."""
from pathlib import Path
import argparse
import os
import subprocess
from B18_flags import WORK, manifest, publish


def trace_shapes(group):
    compiler=Path(os.environ['SystemRoot'])/'Microsoft.NET/Framework64/v4.0.30319/csc.exe'
    input_data=''.join(' '.join(map(str,(n,m,*shape)))+'\n' for n,m,shape in group)
    environment={**os.environ,'TMP':str(WORK),'TEMP':str(WORK)}
    exe=WORK/'B18Cross.exe'
    subprocess.run([compiler,'/nologo','/optimize+','/out:'+str(exe),str(WORK/'B18Cross.cs')],
                   check=True,env=environment,cwd=WORK)
    result=subprocess.run([exe],input=input_data,text=True,capture_output=True,
                          cwd=WORK,env=environment)
    if result.returncode:
        raise RuntimeError(result.stderr)
    records=[]
    for line in result.stdout.splitlines():
        before,after=line.split('|')
        n,m,*shape=map(int,before.split())
        traces={c:int(v) for c,v in (word.split(':') for word in after.split())}
        assert traces['1'*n]>0
        records.append([n,m,shape,traces])
    assert len(records)==len(group)
    return sorted(records)


def compute():
    records=trace_shapes(manifest()['crossing_shapes'])
    return {'method':'Newton plethysm, signed rim hooks and ordinary Pieri', 'shapes':records,
            'integral_traces':sum(len(r[-1]) for r in records)}


if __name__=='__main__':
    q=argparse.ArgumentParser()
    q.add_argument('--verify',action='store_true')
    result=compute()
    publish('B18-crossing.json',result,q.parse_args().verify)
    print(len(result['shapes']),result['integral_traces'],'exact label characters',flush=True)
