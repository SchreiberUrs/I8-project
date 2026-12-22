"""Direct rational three-graph equality on all 787 parents, including 412 outside the Ward chart."""
import json
import gzip
import os
from fractions import Fraction
from math import lcm
from pathlib import Path
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from threading import get_ident
from marked_parents import HERE,AUDIT,compiler

def load_gz(p):
    with gzip.open(HERE/p,"rt") as f:return json.load(f)
def main():
    answer=json.loads((HERE/"literal-654.json").read_bytes())
    co={i:Fraction(c) for i,c in zip(answer["selected_cols"],answer["coefficients_integer_columns"]) if Fraction(c)}
    denominator=lcm(*(c.denominator for c in co.values()))
    numer={i:int(denominator*c) for i,c in co.items()}
    first=load_gz("marked-parents.json.gz")
    extra=load_gz("marked-extra.json.gz")
    nwords=1+max(numer)//9-len(first["words"])
    assert 0<nwords<=len(extra["words"])
    chart={i:r[:nwords] for i,r in zip(extra["ids"],extra["rows"])}
    rest=[i for i in range(787) if i not in chart]
    file=HERE/"654-outside-chart.json.gz"
    if file.is_file():
        hold=load_gz(file.name)
    else:
        research=Path(sys.argv[1]);src=research/"work/second-night";sys.path[:0]=[str(src),str(research)]
        tmp=HERE/"verify-work";tmp.mkdir(exist_ok=True);os.chdir(tmp)
        from center_upper import frame
        compiler(src,tmp)
        wf=tmp/"tail-words.txt";wf.write_text("\n".join(" ".join(map(str,w)) for w in extra["words"][:nwords]))
        parents=json.loads((AUDIT/"parents.json").read_bytes())
        def evaluate(i):
            w,h,a=parents[i];tid=str(get_ident())
            binary=tmp/("frame-"+tid+".bin");binary.write_bytes(frame(w,h,a,-1))
            output=tmp/("verify-%03d.txt"%i)
            cmd=[str(tmp/"DualDotUpper.exe"),str(binary),str(wf),str(output)]
            p=subprocess.run(cmd,capture_output=True)
            if p.returncode:
                if b"OverflowException" not in p.stderr:raise ValueError(p.stderr)
                cmd[0]=str(tmp/"BigUpper.exe");subprocess.run(cmd,check=True)
            table=[list(map(int,l.split())) for l in output.read_text().splitlines()]
            assert len(table)==nwords and all(len(v)==9 for v in table)
            return table
        with ThreadPoolExecutor(max_workers=5) as pool:
            hold=dict(ids=rest,words=extra["words"][:nwords],rows=[])
            for k,row in enumerate(pool.map(evaluate,rest)):
                hold["rows"].append(row)
                if k%100==0:print("outside chart",k,flush=True)
        with gzip.open(file,"wt") as f:json.dump(hold,f,separators=(",",":"))
    assert rest==hold["ids"] and hold["words"]==extra["words"][:nwords]
    chart.update(zip(hold["ids"],hold["rows"]))
    R=load_gz("marked-parent-graph-rows.json.gz"); nonzero=0
    for i,row in enumerate(R):
        flat=[x for word in first["rows"][i]+chart[i] for x in word]
        actual=sum(c*flat[j] for j,c in numer.items())
        target=row[31]-row[32]+row[33]
        assert actual==denominator*target,(i,actual-denominator*target)
        nonzero+=bool(target)
    print("all 787 exact three-graph identities; targets nonzero on",nonzero,"parents")
if __name__=="__main__":main()

