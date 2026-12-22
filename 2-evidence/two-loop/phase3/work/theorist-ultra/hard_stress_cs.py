"""Sew both gravity/three-form action cubics with two right three-form sources to one rigid mixing current."""
from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from hashlib import sha256
from itertools import permutations
from math import lcm
import json,sys
import hard_cs_reduced as red
fc,cs,hp,B,r,ct,s,bm=red.fc,red.cs,red.hp,red.B,red.r,red.ct,red.s,red.bm

@lru_cache(maxsize=None)
def stress(m,j,g):
    v,k=divmod(j,32); L=hp.bil(m,k)[0]
    # Eight times (delta H . G - tr(delta H) G/2). H = (v L + L v)/4.
    H=[]
    for mask,c in L.items():
        i=mask.bit_length()-1;H.extend(((v,i,c),(i,v,c)))
    return tuple(fc.fluxvar({g:1},tuple(H)).items())

def stress_forms():
    buf=(cs.HERE/"hard-first-marked.json").read_bytes();assert sha256(buf).hexdigest()==cs.PIN
    U=defaultdict(Q)
    for j,g,a in json.loads(buf)["components"]:
        a=Q(a)/8
        for m in range(32):
            for k,c in stress(m,j,g):U[m,k]+=a*c
    return r.clean(U)

def reads(U):
    den=lcm(*(v.denominator for v in U.values())); out=defaultdict(lambda:defaultdict(dict))
    for (m,k),c in U.items():
        for ax in (0,1,2,3,4,10):
            for src,b in B.interior(ax,B.items(k)):out[src][ax][m]=b*int(c*den)
    return out,den

def main():
    U=stress_forms();print("stress four-form coordinates",len(U),flush=True)
    X,d=reads(U);h,fs=red.raw.prepare(0,0,0)
    vals=[[Q(0),Q(0)] for i in range(3)]
    for i,o in enumerate(permutations(bm.labels) if "--full" in sys.argv else [bm.labels]):
        if (cs.HERE/"STOP").exists():raise SystemExit("STOP")
        for j,z in enumerate(vals):
            for pair in (0,1):z[pair]+=red.one(h,fs,o,j,pair,X,d)
        if (i+1)%30==0:print(i+1,"orders",flush=True)
    for i,z in enumerate(vals):print("stress prefix",i,"one,pair",*z,sum(z),flush=True)
    result=sum(map(sum,vals));print("stress total",result,flush=True)
    if "--full" in sys.argv:print("stress minus unit CS",result-sum(map(sum,red.EXPECTED)),flush=True)
if __name__=="__main__":main()
