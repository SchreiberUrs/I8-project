"""A12 ordinary bosonic transfer with a left metric and all right degree-two moment marks."""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import permutations
from math import prod,lcm
from hashlib import sha256
from pathlib import Path
from time import monotonic
import json,sys
import hard_rigid_moments as rm
hp,raw,r,bm,cs=rm.hp,rm.raw,rm.r,rm.bm,rm.cs
def main():
    h,fs=raw.prepare(0,0,0);o=bm.labels;qr=hp.rule(3)
    D=lcm(*((v/sum(p)**k).denominator for p,v in qr for k in (4,5,6)))
    den=D*6**5*prod(fs[i][2] for i in o);full="--full" in sys.argv;out=defaultdict(int);start=monotonic()
    for i,o in enumerate(permutations(bm.labels) if full else [bm.labels]):
        if (cs.HERE/"STOP").exists():raise SystemExit("STOP")
        P=rm.geometry(h,o,range(6),qr);W=rm.measure(P,qr,D)
        for src in bm.pf.bp.allC+bm.pf.bp.allH:
            z,y=rm.right(P,fs,o,0,src)
            for (ks,w),Z in zip(W,(y,z)):
                for j,v in Z.items():
                    if j>=0:continue
                    for k,c in zip(ks,w@v):
                        if c:out[j,src,k]+=int(c)
        if (i+1)%20==0:print(i+1,"orders",round(monotonic()-start,1),flush=True)
    print("A ordinary left metric",sum(bool(c) for c in out.values()),flush=True)
    if "--save" in sys.argv:
        assert full
        data={"fixture":0,"orientation":0,"axis":0,"labels":bm.labels,"orders":120,"denominator":str(den),
              "script_sha256":sha256(Path(__file__).read_bytes()).hexdigest(),
              "components":[[m,j,list(k),str(c)] for (m,j,k),c in sorted(out.items()) if c]}
        (cs.HERE/"hard-first-ordinary-bos-metric.json").write_text(json.dumps(data,separators=(",",":"))+"\n",encoding="utf-8")
if __name__=="__main__":main()
