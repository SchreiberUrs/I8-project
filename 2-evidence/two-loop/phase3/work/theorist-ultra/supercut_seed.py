"""Symbolic normalization polynomial of the canonical seven-leg Pfaffian chart."""
from collections import defaultdict
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
import seven_leg_pfaffian as v
p,r,B=v.pf,v.r,v.B
HERE=Path(__file__).resolve().parent
PIN="e01e085269f4acf4fa9283e5368a60755cf7a53ff804cbb85e06846cb8f93aaf"


def terms():
    forms=[B.wedge(f)[0] for f in r.forms_for(p.seed)]
    state={(B.wedge(p.right)[0],(),False):1}
    for j in range(4,-1,-1):
        nxt=defaultdict(int)
        for (src,mon,hasq),a in state.items():
            mark=j if src<0 else j+1
            for mu in tuple(range(5))+(() if hasq else (10,)):
                for k,co in B.step(forms[j],mu,src):
                    x=co*a*(-1 if src>0 and k>0 else 1)
                    if mu==10:
                        nxt[k,mon,True]+=x
                    else:
                        nxt[k,tuple(sorted(mon+(mu,))),hasq]+=x
                        if mu<mark: nxt[k,mon,hasq]+=x
        state={k:c for k,c in nxt.items() if c}
    read=B.lowered(B.wedge(p.left)[0])[0]
    return {mon:Q(c,6**5) for (k,mon,q),c in state.items() if q and k==read}


if __name__=="__main__":
    assert sha256((HERE/"seven_leg_pfaffian.py").read_bytes()).hexdigest()==PIN
    z=terms()
    assert z=={m:4 for m in ((0,4),(0,0,4),(0,1,4),(0,0,1,4))}
    print("4*x0*x4*(1+x0)*(1+x1)",sorted(z.items()))
