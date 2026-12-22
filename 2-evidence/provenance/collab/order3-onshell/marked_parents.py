"""Generate exact charged-root parent traces. Each of the nine columns marks one role of a positive preimage word."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import gzip
import json
import os
from pathlib import Path
from random import Random
import subprocess
import sys
from threading import get_ident

HERE=Path(__file__).resolve().parent
COLLAB=HERE.parent
AUDIT=COLLAB/"audit-order3"/"upper-test"


def positive_words(count):
    words=[list(map(int,l.split())) for l in (AUDIT/"words.txt").read_text().splitlines()]
    rng=Random(950654)
    while len(words)<count:
        # Add the second word family too. Four vector slots, one split-form, four volume factors.
        if len(words)%2:
            # 14 target derivatives: each vector twice, each form once, one extra derivative.
            w=list(range(9))+list(range(4))+[rng.randrange(9)]
            rng.shuffle(w)
            if w[0]==0 or w[1]==3 or any(len({5+j,*w[2+3*j:5+3*j]})!=4 for j in range(4)):continue
        else:
            w=list(range(9))+list(range(6))
            rng.shuffle(w)
            if any(w[i]==i for i in range(6)) or any(len({6+j,*w[6+3*j:9+3*j]})!=4 for j in range(3)):continue
        if w not in words:words.append(w)
    return words[:count]


def compiler(source,dest):
    csc=Path(os.environ["WINDIR"])/"Microsoft.NET/Framework64/v4.0.30319/csc.exe"
    for name in ("DualDotUpper","BigUpper"):
        s=(source/(name+".cs")).read_text(encoding="utf-8-sig")
        s=s.replace("BigInteger Eval(int[] g)","BigInteger[] Eval(int[] g)")
        i=s.index("bool[] skip=new bool[9];",s.index("BigInteger[] Eval"))
        j=s.index("foreach(var p",i)
        s=s[:i]+"var bins = new BigInteger[9];\n        "+s[j:]
        i=s.index("try{total=checked(total+val)")
        j=s.index("static void Main",i)
        s=s[:i]+"""// The positive-frequency charged tester has external index seven.
            // Its role in the preimage is the unique r with p[r] == 7.
            bins[Array.IndexOf(p, 7, 0, 9)] += val;
        }
        for(int r=0;r<9;r++)bins[r]*=mult;
        return bins;
    }
    """+s[j:]
        s=s.replace("w.WriteLine(fr.Eval(g));",'w.WriteLine(string.Join(" ",fr.Eval(g).Select(x=>x.ToString())));')
        cs=dest/(name+".cs");cs.write_text(s,encoding="utf-8")
        subprocess.run([str(csc),"/nologo","/optimize+","/reference:System.Numerics.dll","/out:"+str(dest/(name+".exe")),str(cs)],check=True)


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("research",type=Path)
    parser.add_argument("--words",type=int,default=72)
    parser.add_argument("--jobs",type=int,default=3)
    parser.add_argument("--end",type=int,default=787)
    opt=parser.parse_args()
    src=opt.research/"work"/"second-night"
    tmp=HERE/"parent-work";tmp.mkdir(exist_ok=True)
    os.chdir(tmp)
    sys.path[:0]=[str(src),str(opt.research)]
    from center_upper import frame
    compiler(src,tmp)
    words=positive_words(opt.words)
    wf=tmp/("words-%d.txt"%len(words));wf.write_text("\n".join(" ".join(map(str,w)) for w in words))
    parents=json.loads((AUDIT/"parents.json").read_bytes())
    def run(i):
        result=tmp/("r-%03d-%d.txt"%(i,len(words)))
        if result.is_file() and len(result.read_text().splitlines())==len(words):return
        w,h,a=parents[i];tid=str(get_ident())
        binary=tmp/("frame-"+tid+".bin");binary.write_bytes(frame(w,h,a,-1))
        job=tmp/("job-"+tid+".txt")
        command=[str(tmp/"DualDotUpper.exe"),str(binary),str(wf),str(job)]
        p=subprocess.run(command,capture_output=True)
        if p.returncode:
            if b"OverflowException" not in p.stderr:raise ValueError(p.stderr)
            command[0]=str(tmp/"BigUpper.exe")
            subprocess.run(command,check=True)
        result.write_bytes(job.read_bytes())
    with ThreadPoolExecutor(max_workers=opt.jobs) as pool:
        for i,_ in enumerate(pool.map(run,range(opt.end))):
            if i%50==0:print("parent",i,flush=True)
    if opt.end==len(parents):
        old=json.loads((AUDIT/"raw-traces.json").read_bytes())
        rows=[]
        for i,record in enumerate(old):
            table=[list(map(int,l.split())) for l in (tmp/("r-%03d-%d.txt"%(i,len(words)))).read_text().splitlines()]
            assert all(sum(row)==v for row,v in zip(table[:min(24,len(words))],record))
            rows.append(table)
        with gzip.open(HERE/"marked-parents.json.gz","wt") as f:
            json.dump(dict(words=words,rows=rows),f,separators=(",",":"))
        print("exact marked tensor parent table; all cyclic controls passed",flush=True)

if __name__=="__main__":main()

