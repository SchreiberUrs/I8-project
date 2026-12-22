"""Compile and run the open-index evaluator and optionally compare its full decompressed output."""
import argparse
import gzip
import os
from pathlib import Path
import subprocess
from B19_scratch import scratch

from B18_flags import WORK


def main(rank,density,verify):
    tag='density' if density else 'full'
    dest=WORK/f'B19-pauli-endpoints-{rank}-{tag}.bin.gz'
    compiler=Path(os.environ['SystemRoot'])/'Microsoft.NET/Framework64/v4.0.30319/csc.exe'
    with scratch('check-pauli-') as tmp:
        env={**os.environ,'TEMP':str(tmp),'TMP':str(tmp)}
        out=Path(tmp)/dest.name if verify else dest
        exe=Path(tmp)/'B19Pauli.exe' if verify else WORK/'B19Pauli.exe'
        subprocess.run([compiler,'/nologo','/optimize+','/out:'+str(exe),str(WORK/'B19Pauli.cs')],
                       env=env,cwd=WORK,check=True)
        subprocess.run([exe,str(WORK/'B19-pauli-background.bin.gz'),str(WORK/f'B19-pauli-flat-{rank}.bin.gz'),
                        str(out),tag],env=env,cwd=WORK,check=True)
        if verify:
            with gzip.open(out,'rb') as local,gzip.open(dest,'rb') as archived:
                while True:
                    chunk=local.read(1<<20)
                    assert chunk==archived.read(1<<20),'regenerated Pauli endpoint differs'
                    if not chunk:break


if __name__=='__main__':
    cli=argparse.ArgumentParser();cli.add_argument('rank',type=int,choices=(4,8))
    cli.add_argument('--density',action='store_true');cli.add_argument('--verify',action='store_true')
    v=cli.parse_args();main(v.rank,v.density,v.verify)
