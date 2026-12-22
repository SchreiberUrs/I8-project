"""Whole independently ordered A12 Pauli allocation in exact integer simplex moments."""
import json
from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations,permutations
from hashlib import sha256
from pathlib import Path
from time import monotonic
import sys
import hard_pauli as hp
raw,r,s,B=hp.raw,hp.r,hp.s,hp.B
HERE=raw.pf.HERE


def one(h,fs,o,marked):
    sources=([B.wedge(I)[0] for I in combinations(range(11),3) if sum(hp.il.pf.vw(i) for i in I)>=0]
             if marked else range(352))
    out=defaultdict(Q)
    for w,pts in hp.il.rule(3 if marked else 2):
        group=defaultdict(int); den=0
        for p in pts:
            node=raw.route(h,o,p)[-1]
            for src in sources:
                z0,z1,d,k=raw.integer_calculate(h,fs,o,p,src,not marked)
                den=d*sum(p)**(k-1+int(marked))
                if marked:
                    du,sg=B.lowered(src)
                    for i,a in node:
                        f,b=B.wedge((i,)+B.items(du))
                        if b:
                            sc=a*b*sg
                            for j,c in z1.items(): group[j,f]+=sc*c
                    f,b=B.wedge((10,)+B.items(du))
                    if b:
                        sc=b*sg
                        for j,c in z0.items(): group[j,f]+=sc*c
                else:
                    for j,c in z1.items(): group[j,src]+=c
        scale=w/den
        for key,c in group.items():
            if c: out[key]+=c*scale
    return r.clean(out)


def flatten(table):
    return {(j,k):v for j,row in table.items() for k,v in row.items()}


def rows(table):
    ans=defaultdict(dict)
    for (j,k),v in table.items(): ans[j][k]=v
    return ans


def checkpoint(path,z,done,labels,signature,save):
    if not save: return
    data={"program_sha256":signature,"fixture":0,"orientation":0,"axis":0,"labels":labels,
          "completed":done,"components":[[j,k,str(v)] for (j,k),v in sorted(z.items()) if v]}
    tmp=path.with_suffix(".partial")
    tmp.write_text(json.dumps(data,separators=(",",":"))+"\n",encoding="utf-8")
    tmp.replace(path)


def labelled(h,fs,labels,marked,signature,save):
    path=HERE/("hard-first-marked.json" if marked else "hard-first-rarita.json")
    pos=0; z=defaultdict(Q)
    if save and path.exists():
        data=json.loads(path.read_text(encoding="utf-8"))
        assert data["labels"]==list(labels) and data["program_sha256"]==signature
        pos=data["completed"]
        z.update({(j,k):Q(c) for j,k,c in data["components"]})
    orders=list(permutations(labels))
    start=monotonic()
    for i in range(pos,120):
        if (HERE/"STOP").exists():
            checkpoint(path,z,i,labels,signature,save)
            raise SystemExit("STOP observed at order boundary")
        v=one(h,fs,orders[i],marked)
        for key,c in v.items(): z[key]+=c
        if (i+1)%10==0:
            checkpoint(path,z,i+1,labels,signature,save)
            print("mixed" if marked else "Rarita",i+1,"orders; seconds",round(monotonic()-start,1),flush=True)
    return rows(r.clean(z))


if __name__=="__main__":
    assert sha256((HERE/"hard_raw_line.py").read_bytes()).hexdigest()==hp.PIN
    signature=sha256(Path(__file__).read_bytes()+(HERE/"hard_pauli.py").read_bytes()+
                     (HERE/"hard_raw_line.py").read_bytes()).hexdigest()
    h,fs=raw.prepare(0,0,0)
    if "--full" in sys.argv:
        X=labelled(h,fs,hp.A,False,signature,"--save" in sys.argv)
        M=labelled(h,fs,hp.D,True,signature,"--save" in sys.argv)
    else:
        X=rows(one(h,fs,hp.A,False)); M=rows(one(h,fs,hp.D,True))
    v=hp.contract(X,M)
    if "--full" not in sys.argv:
        assert v==(Q(2791797887,125709179904000),-Q(23446360891,879964259328000))
    print("components",sum(map(len,X.values())),sum(map(len,M.values())),"connection and flux",*v,"sum",sum(v),flush=True)

