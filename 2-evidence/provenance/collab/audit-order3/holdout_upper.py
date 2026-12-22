"""Direct evaluation of two centered classical rows on fresh global words."""
from direct_upper import DATA, ROOT, SECOND, PACKET, det4
from threading import get_ident
from itertools import combinations
from concurrent.futures import ThreadPoolExecutor
import struct
import sys
import subprocess
import json

def run():
    sys.path[:0]=[str(SECOND),str(ROOT)]
    from center_upper import frame
    jobs=[];dots=[]
    with (PACKET/'d9-ordinary-cubic-frames.bin').open('rb') as f:
        count,=struct.unpack('<i',f.read(4))
        for j in range(count):
            raw=list(struct.iter_unpack('<8i',f.read(256)));f.read(336)
            if j not in (83,164):continue
            h=[r[:4] for r in raw];a=[r[4:] for r in raw]
            for i,k in combinations(range(8),2):
                d=det4(h[i],a[i],h[k],a[k])
                if not d:continue
                hs=[t for l,t in enumerate(h) if l not in (i,k)]
                pol=[t for l,t in enumerate(a) if l not in (i,k)]
                for w,factor in ((tuple(x+y for x,y in zip(h[i],h[k])),d),(h[i],-d),(h[k],-d)):
                    jobs.append((w,hs,pol));dots.append((j,factor))
    def eval_one(fx):
        file=DATA/f'hold-{get_ident()}.bin';out=DATA/f'hold-{get_ident()}.txt'
        file.write_bytes(frame(*fx,-1))
        p=subprocess.run([SECOND/'DualDotUpper.exe',file,DATA/'words.txt',out],capture_output=True)
        if p.returncode:
            if b'OverflowException' not in p.stderr:raise RuntimeError(p.stderr)
            subprocess.run([SECOND/'BigUpper.exe',file,DATA/'words.txt',out],check=True)
        return list(map(int,out.read_text().split()))
    rows={j:[0]*24 for j in (83,164)}
    with ThreadPoolExecutor(max_workers=2) as pool:
        for (j,f),v in zip(dots,pool.map(eval_one,jobs)):
            for k,t in enumerate(v):rows[j][k]+=f*t
    (DATA/'holdout-actual.json').write_text(json.dumps(rows,separators=(',',':')))
    print('fully expanded binary parents',len(jobs),'reads',sum(map(len,rows.values())),flush=True)

if __name__=='__main__':run()

