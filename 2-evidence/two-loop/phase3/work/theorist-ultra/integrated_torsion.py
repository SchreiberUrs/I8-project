"""Contract two full open-current tables against the Pauli and quadratic SUSY tensors."""
from collections import defaultdict
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
import json
import sys
import central_torsion as ct

b,r,s=ct.b,ct.r,ct.s
HERE=Path(__file__).resolve().parent
PIN={"central_torsion.py":"51d7f7c79cb1edaa13198c4372910cd55913d45d4904333a50bd83431419ad71",
     "ordered-rarita.json":"18f8d18cadfb0dee41574854d8df96f5fe7fe17eefce9c9a39fa4e890e43bff2",
     "ordered-marked.json":"d352baf9416001101fb3230348cf4ac919647ee94e20a094ad4c3455fc87d06b"}
perm=(1,2,3,4,0)
B=[[0]*5 for _ in range(5)]
for a,c,v in ((0,1,1),(0,3,-1),(1,2,2),(2,4,1),(3,4,1)):
    B[a][c]=v; B[c][a]=-v


def rows(name):
    out=defaultdict(dict)
    with (HERE/name).open(encoding="utf-8") as f:
        z=json.load(f)
    for i,j,c in z["components"]:
        out[i][j]=Q(c)
    return dict(out)


def source_basis(j,k,BB,pi):
    v,m=divmod(j,32); w,n=divmod(k,32)
    U=(ct.singleton(v),{m:1})
    W=(ct.rotate(ct.permute(ct.singleton(w),pi),BB),ct.spin_rotate(ct.permute({n:1},pi),BB))
    u,sp=U; v,t=W
    P=ct.exterior(u,v)
    L=r.clean({1<<i:ct.beta(sp,ct.gamma(ct.singleton(r.dual(i)),t)) for i in range(11)})
    D=r.clean({1<<i|1<<i2:ct.beta(sp,s.add(*((c,dict(r.blade((r.dual(i),r.dual(i2)),z)))
                   for z,c in t.items()))) for i in range(11) for i2 in range(i+1,11)})
    return P,L,ct.exterior(P,D)


def contraction(F,M,BB,pi,ghosts):
    out={xi:[Q(0),Q(0)] for xi in ghosts}
    for k,H in M.items():
        form=ct.rotate(ct.permute(H,pi),BB)
        for j,read in F.items():
            P,L,flux=source_basis(j,k,BB,pi)
            if not P or not (L or flux): continue
            pull=ct.pull_vertex(read,form)
            if not pull: continue
            for xi in ghosts:
                spin={xi:1}
                Fc=ct.gamma(flux,spin)
                for a in range(11):
                    y=r.dual(a)
                    omega=s.add((L.get(1<<a,0),P),(1,ct.exterior(L,ct.ins(y,P))))
                    spin_conn=ct.gamma(omega,spin)
                    spin_flux=s.add((1,ct.gamma(ct.singleton(y),Fc)),(-3,ct.gamma(ct.ins(y,flux),spin)))
                    out[xi][0]+=Q(sum(c*pull.get(32*a+i,0) for i,c in spin_conn.items()),16)
                    out[xi][1]+=Q(sum(c*pull.get(32*a+i,0) for i,c in spin_flux.items()),48)
    return out


def main():
    for n,h in PIN.items():
        assert sha256((HERE/n).read_bytes()).hexdigest()==h
    tag='labelled' if '--all' in sys.argv else 'ordered'
    F=rows(tag+'-rarita.json')
    M=rows(tag+'-marked.json')
    ghosts=(0,3,5,15)
    result=contraction(F,M,B,perm,ghosts)
    print(tag,"input rows",len(F),len(M),flush=True)
    for i,(x,y) in result.items(): print("ghost",i,"spin",x,"flux",y,"total",x+y,flush=True)


if __name__=="__main__":
    main()
