"""Read the released strict hard geometry and the A12 one-gravitino lift without mutations."""
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import runpy
from zipfile import ZipFile
import central_torsion as ct

HERE=Path(__file__).resolve().parent
PROJECT=HERE.parents[1]
PUBLIC=PROJECT.parent/"I8"/"2-evidence"
CERT=PUBLIC/"provenance"/"collab"/"certificates"
GEOM=CERT/"order3-diagnostics"/"ordinary-transfer"/"D9-ordinary-ten-wave.zip"
FIX=CERT/"order3-centered-separation"/"order3-centered-separation.zip"
DUAL=CERT/"order3-diagnostics"/"D2-audit.zip"
GATE=PUBLIC/"two-loop"/"gateA"/"A2-clifford-lab.py"
LIFT=PROJECT/"loop"/"two-loop-A"/"work"/"A0012-charged-lift.json"
PINS={GEOM:"a4d3649c7eb9e4678d8a3c737086c4b1f517c87d8d658075f2c136410dfac4be",
      FIX:"32f7c29126fba5b1ecacf816a117a83278af0cb06d000e59bfcbe4e9fbf88a83",
      DUAL:"a8e33ba712707e702e066a89f388e53eb6df6483f5c804991374a006b2b72577",
      GATE:"298369dc2f6f48a52cf299d0b3fc49b68a2a2e3d25faacf8fc88974d16c325ff",
      LIFT:"c830c1255402d3a66f443b6a0d56e9fe3b47bf64813d7d6b3c3f3d8c12ae3048"}
G=runpy.run_path(str(GATE))
pairs=list(combinations(range(5),2))
r,B,s=ct.r,ct.b,ct.s
R=(1,2,3,5,1)


def archive(path,name):
    with ZipFile(path) as z: return json.loads(z.read(name))


def geom(): return tuple(tuple(p) for p in archive(GEOM,"d9-ordinary-cut-coverage.json")["geometries"][0]["center"])


def fixtures():
    z=archive(FIX,"compact-fixed-reference-tests.json")
    d=archive(DUAL,"d2-source-only-dual.json")
    assert z["labels"]==d["spectrum"]
    return [(j,v,int(w)) for j,(v,w) in enumerate(zip(z["fixtures"],d["raw_integer_covector"])) if int(w)]


def iota(v,X):
    return s.add(*((a,G["formcontract"](X,i)) for i,a in enumerate(v) if a))


def form(h,a): return {k<<5:c for k,c in iota(a,iota(h,{31:1})).items()}


def Jspin(mask):
    out={31:Q(1)}
    for i in reversed(range(5)):
        if mask&(1<<i): out=ct.gamma({1<<(5+i):1},out)
    return out


def spin_change(psi):
    return s.add(*((a*(-1 if u==10 else 1),{32*u+j:c for j,c in Jspin(m).items()})
                   for (u,m),a in psi.items()))


def screen(h):
    for i in range(4):
        v=tuple(int(i==j) for j in range(4))+(-R[i],)
        c=sum(x*y for x,y in zip(v,h))
        if c: return tuple(Q(x,c) for x in v)
    raise ValueError(h)


def exceptional(orientation,axis):
    h=geom()
    ops=json.loads(LIFT.read_text(encoding="utf-8"))[4*orientation+axis]["ops"]
    a=tuple(int(i==axis) for i in range(5))
    out={}
    for j in (8,9):
        k=h[j]; pv={i:x for i,x in enumerate(k) if x}; n=screen(k)
        if j==8+orientation:
            x=a[:4]+(-Q(k[axis],k[4]),)
            Z=(1,{(5+i,m):c*b for i,c in enumerate(x) for m,b in iota(k,{31:1}).items() if c})
        else: Z=(0,({},form(k,a)))
        for leg,idx in ops:
            if leg!=j: continue
            mask=1<<idx if idx<5 else sum(1<<i for i in pairs[idx-5])
            Z=G["charge"](pv,{mask:1},Z)
        if Z[0]:
            J=Z[1]
            alpha=s.add(*((n[i],{m:a for (u,m),a in J.items() if u==i}) for i in range(5)))
            q=s.add((1,J),(-1,{(i,m):c*x for i,c in pv.items() for m,x in alpha.items()}))
            out[j]=(1,spin_change(q))
        else:
            H,C=Z[1]
            # Subtract the de Donder gauge wave, as in the A12 native chart.
            H={key:value for key,value in H.items() if key[0]<=key[1]}
            hv={i:sum(n[j]*H.get(tuple(sorted((j,i))),0) for j in range(5)) for i in range(11)}
            hh=sum(n[j]*hv[j] for j in range(5))
            vv={i:hv[i]-Q(hh,2)*pv.get(i,0) for i in range(11)}
            assert all(H.get((i,l),0)==pv.get(i,0)*vv[l]+pv.get(l,0)*vv[i]
                       for i in range(11) for l in range(i,11))
            nc=iota(n,C)
            c=s.add((1,C),(-1,G["formwed_vec"](pv,nc)))
            assert all(all(i<5 for i in B.items(m)) for m in c)
            out[j]=(0,c)
    return out


def row(j,orientation,axis):
    h=geom(); fi=next(x for x in fixtures() if x[0]==j)
    _,(species,mom,dirs),weight=fi
    assert all(tuple(p)+(0,)==k for p,k in zip(mom,h))
    slots=[(0,form(h[i],tuple(dirs[i])+(0,))) for i in range(8)]
    Z=exceptional(orientation,axis)
    return h,slots+[Z[8],Z[9]],weight


if __name__=="__main__":
    for name,h in PINS.items(): assert sha256(name.read_bytes()).hexdigest()==h
    h=geom(); live=fixtures()
    for m in range(32):
        x=Jspin(m)
        for j in range(11):
            z=G["gamma"](j,{m:1})
            assert s.add(*((a,Jspin(k)) for k,a in z.items()))==s.add(
                (-1 if j==10 else 1,ct.gamma({1<<j:1},x)))
        assert ct.beta(x,Jspin(31-m))==-32*G["bil"]({m:1},{31-m:1})
    print("nonzero covector rows",len(live),"first",[(j,w) for j,_,w in live[:3]])
    for ori in (0,1):
        h,states,w=row(live[0][0],ori,0)
        print("orientation",ori,"external coordinate counts",[len(z) for _,z in states],
              "charged samples",[(t,list(z.items())[:2]) for t,z in states[8:]],flush=True)

