"""All right metric ports of the ordinary mixed line, with up to two right momentum factors."""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import permutations
from math import lcm,prod
from pathlib import Path
from hashlib import sha256
from time import monotonic
import json,sys
import numpy as np
import hard_rigid_moments as rm
mx,bm,hp,raw,r,cs=rm.mx,rm.bm,rm.hp,rm.raw,rm.r,rm.cs

def main():
    h,fs=raw.prepare(0,0,0);qr=hp.rule(3)
    D=lcm(*((v/sum(p)**k).denominator for p,v in qr for k in (5,6,7)))
    vert=prod(fs[i][2] for i in hp.D)*lcm(*(6**(4-d)*324**(d+1) for d in range(5)))
    full="--full" in sys.argv;out=defaultdict(int);start=monotonic()
    for i,o in enumerate(permutations(hp.D) if full else [hp.D]):
        if (cs.HERE/"STOP").exists():raise SystemExit("STOP")
        P,ds,_=mx.prepare(h,o)
        # Degree 6 ordinary numerator on B vs degree 5 on the reduced rigid line.
        W=rm.measure(P,[(p,v/sum(p)) for p,v in qr],D)
        for src in bm.pf.bp.allH:
            z,y,den=mx.run(h,fs,o,P,ds,src);assert vert%den==0
            for (ks,w),Z in zip(W,(y,z)):
                for j,v in Z.items():
                    assert isinstance(v,np.ndarray)
                    for key,c in zip(ks,w@v):
                        if c:out[j,src,key]+=int(c)*(vert//den)
        if (i+1)%10==0:print(i+1,"orders",round(monotonic()-start,1),flush=True)
    print("B metric moments",sum(bool(c) for c in out.values()),"seconds",round(monotonic()-start,1),flush=True)
    # Direct unbatched test of all moments on two input and three output coordinates.
    os=permutations(hp.D) if full else [hp.D]
    tests=((-1,289),(-2,290),(-11,256))
    direct=defaultdict(Q)
    for o in os:
        for src,j in tests:
            for p,w in qr:
                a,b=raw.calculate(h,fs,o,p,src)
                if j not in a and j not in b:continue
                R=dict(raw.route(h,o,p)[-1]);d=sum(p)
                for key in rm.keys:
                    n=int(10 in key);c=(a if n else b).get(j,0)
                    direct[j,src,key]+=w*c*prod(Q(R.get(ax,0),d) for ax in key if ax!=10)
    for src,j in tests:
        for key in rm.keys:assert direct[j,src,key]==Q(out[j,src,key],D*vert)
    print(len(tests)*len(rm.keys),"direct selected moment entries, nonzero",sum(bool(v) for v in direct.values()),flush=True)
    if "--save" in sys.argv:
        assert full
        data={"fixture":0,"orientation":0,"axis":0,"labels":hp.D,"orders":120,"denominator":str(D*vert),
              "script_sha256":sha256(Path(__file__).read_bytes()).hexdigest(),
              "components":[[m,j,list(k),str(c)] for (m,j,k),c in sorted(out.items()) if c]}
        (cs.HERE/"hard-first-mixed-metric.json").write_text(json.dumps(data,separators=(",",":"))+"\n",encoding="utf-8")
if __name__=="__main__":main()
