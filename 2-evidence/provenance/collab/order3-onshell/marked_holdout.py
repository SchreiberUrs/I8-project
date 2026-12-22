"""Re-evaluate unseen marked parents without fitting a graph coefficient on them."""
from fractions import Fraction
from pathlib import Path
import importlib.util
import gzip
import io
import zipfile
import json
from random import Random
import subprocess
import sys
import os
from marked_parents import HERE,COLLAB,compiler
from marked_image import P,mod,rankcert

def main():
    research=Path(sys.argv[1]);src=research/"work/second-night"
    old=sys.argv[:]
    packet=COLLAB/"certificates/order3-diagnostics/ordinary-transfer"
    sys.argv=["direct_upper.py","holdout",str(research),str(packet),""]
    path=COLLAB/"audit-order3/direct_upper.py"
    s=importlib.util.spec_from_file_location("old_direct",path)
    old_direct=importlib.util.module_from_spec(s);s.loader.exec_module(old_direct)
    sys.argv=old
    import numpy as np
    sys.path[:0]=[str(src),str(research)]
    tmp=HERE/"holdout-work";tmp.mkdir(exist_ok=True);os.chdir(tmp)
    from center_upper import frame
    compiler(src,tmp)
    with gzip.open(HERE/"marked-parents.json.gz","rt") as f:tab=json.load(f)
    with gzip.open(HERE/"marked-parent-graph-rows.json.gz","rt") as f:R=mod(json.load(f))
    H=mod([[n for w in row for n in w] for row in tab["rows"]])
    X=R.inv()*H
    words=tab["words"]
    wf=tmp/"words.txt";wf.write_text("\n".join(" ".join(map(str,w)) for w in words))
    with zipfile.ZipFile(packet/"D9-ordinary-ten-wave.zip") as z:
        graphs=np.loadtxt(io.BytesIO(z.read("d9-local-graphs.txt")),dtype=int)
    inp=json.loads((HERE/"marked-image.json").read_bytes())["exact_witness"]
    coords=list(map(Fraction,inp["graph_coords"]));col=inp["column"]
    selected=set(json.loads((COLLAB/"audit-order3/upper-test/indices.json").read_bytes()))
    old_direct.SEPARATION=COLLAB/"certificates/order3-centered-separation/order3-centered-separation.zip"
    _,all_parents=old_direct.fixtures()
    choices=[next(j for j in range(base,base+729) if j not in selected) for base in (864,1631,2341)]
    report=[]
    for fixture in choices:
        w,h,a=all_parents[fixture]
        row=old_direct.raw_parent([w,h,a],graphs)
        binary=tmp/"frame.bin";binary.write_bytes(frame(w,h,a,-1))
        out=tmp/"result.txt"
        cmd=[str(tmp/"DualDotUpper.exe"),str(binary),str(wf),str(out)]
        done=subprocess.run(cmd,capture_output=True)
        if done.returncode:
            if b"OverflowException" not in done.stderr:raise ValueError(done.stderr)
            cmd[0]=str(tmp/"BigUpper.exe");subprocess.run(cmd,check=True)
        actual=[int(x) for x in out.read_text().split()]
        assert len(actual)==648 and mod([row])*X==mod([actual])
        assert -8*sum(v*t for v,t in zip(row,coords))==actual[col]
        report.append(dict(fixture=fixture,w=w,h=h,a=a,witness_integer_before_division=actual[col],
                           all_mod_count=len(actual),nonzero_mod=sum(bool(x%P) for x in actual)))
    from marked_image import read
    sep=COLLAB/"certificates/order3-centered-separation/order3-centered-separation.zip"
    G=mod(read(sep,"local-data.json.gz")["binary"])
    minor=rankcert(G*X*pow(-8,-1,P))
    (HERE/"marked-holdout.json").write_text(json.dumps(dict(holdouts=report,marked_only_binary_minor=minor),indent=1))
    print([(t["nonzero_mod"],t["witness_integer_before_division"]) for t in report],minor["rank"],minor["det"])
if __name__=="__main__":main()
