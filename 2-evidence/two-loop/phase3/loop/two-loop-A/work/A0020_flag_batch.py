"""Sequential, single-core lanes for the A20 finite character calculations."""
from pathlib import Path
import json,os,subprocess,sys
ROOT=Path(__file__).resolve().parent;TRACK=ROOT.parent
def main():
    lane=int(sys.argv[1]);jobs=[]
    if lane==0:
        jobs.extend((8,'ideal',k) for k in ('01','10','11'))
        for m,mode in ((6,'body'),(6,'ideal'),(5,'body'),(4,'body')):
            jobs.extend((m,mode,k) for k in ('00','01','10','11'))
    else:
        for m,mode in ((7,'ideal'),(7,'body'),(5,'ideal'),(4,'ideal'),(8,'body')):
            jobs.extend((m,mode,k) for k in ('00','01','10','11'))
    for m,mode,k in jobs:
        if any((d/x).exists() for d in (TRACK,TRACK.parent) for x in ('STOP','PAUSE')):return
        path=ROOT/f'A0020-flag-{m}-{mode}-{k}.json'
        if path.exists() and path.stat().st_size:
            json.loads(path.read_bytes());continue
        cmd=[sys.executable,'-X','utf8','-B',str(ROOT/'A0020_flag_counts.py'),str(m),mode,k]
        proc=subprocess.run(cmd,cwd=TRACK,capture_output=True)
        if proc.returncode:raise RuntimeError(f'{m} {mode} {k}: '+proc.stderr.decode('utf-8',errors='replace'))
        result=json.loads(proc.stdout);assert result['mode']==mode
        temp=path.with_suffix('.part');temp.write_bytes(proc.stdout);os.replace(temp,path)
        print(f'{m} {mode} {k} {result["seconds"]:.1f}',flush=True)
if __name__=='__main__':main()
