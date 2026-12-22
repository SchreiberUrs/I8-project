"""Evaluate a further set of globally positive marked volumes on a full local Ward chart."""
from concurrent.futures import ThreadPoolExecutor
from threading import get_ident
from pathlib import Path
import subprocess
import gzip
import json
import sys
import os
from marked_parents import HERE,AUDIT,positive_words,compiler

def main():
    research=Path(sys.argv[1]);n=int(sys.argv[2]) if len(sys.argv)>2 else 256
    src=research/"work/second-night"
    sys.path[:0]=[str(src),str(research)]
    tmp=HERE/"extra-work";tmp.mkdir(exist_ok=True)
    os.chdir(tmp)
    from center_upper import frame
    compiler(src,tmp)
    ids=json.loads((HERE/"marked-chart.json").read_bytes())
    words=positive_words(72+n)[72:]
    wf=tmp/("extra-%d.txt"%n);wf.write_text("\n".join(" ".join(map(str,w)) for w in words))
    allp=json.loads((AUDIT/"parents.json").read_bytes())
    def run(i):
        tid=str(get_ident());job=tmp/("job-"+tid+".txt")
        dest=tmp/f"r-{i}-{n}.txt"
        if not dest.exists() or len(dest.read_text().splitlines())!=n:
            w,h,a=allp[i]
            binary=tmp/("frame-"+tid+".bin");binary.write_bytes(frame(w,h,a,-1))
            cmd=[str(tmp/"DualDotUpper.exe"),str(binary),str(wf),str(job)]
            p=subprocess.run(cmd,capture_output=True)
            if p.returncode:
                if b"OverflowException" not in p.stderr:raise ValueError(p.stderr)
                cmd[0]=str(tmp/"BigUpper.exe");subprocess.run(cmd,check=True)
            dest.write_bytes(job.read_bytes())
        return [[int(x) for x in l.split()] for l in dest.read_text().splitlines()]
    with ThreadPoolExecutor(max_workers=5) as pool:
        rows=[]
        for i,v in enumerate(pool.map(run,ids)):
            rows.append(v)
            if i%50==0:print("chart row",i,flush=True)
    with gzip.open(HERE/"marked-extra.json.gz","wt") as f:json.dump(dict(words=words,ids=ids,rows=rows),f,separators=(",",":"))
if __name__=="__main__":main()

