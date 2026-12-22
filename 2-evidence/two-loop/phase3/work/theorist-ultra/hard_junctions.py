"""All four bosonic action corners on one fixed A12 rigid-spin mixing allocation."""
from collections import defaultdict
from functools import lru_cache
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
from math import prod
from pathlib import Path
import json,runpy,sys
import hard_metric_port as met
import hard_stress_cs as stress
red,pos,cs,bm,hp,B,r,s,ct=met.red,met.pos,met.cs,met.bm,met.hp,met.B,met.r,met.s,met.ct
fc=red.fc
axes=(0,1,2,3,4,10)
gravfile=cs.HERE.parents[1]/"loop/two-loop-A/work/gravity_cubic_cost.py"
gravpin="4436439534f3734efc16b824b182c76046d7162a90fcfed0a3c9fe74aad79fb3"

def moments(name,script):
    data=json.loads((cs.HERE/name).read_text(encoding="utf-8"))
    assert data["orders"]==120 and data["script_sha256"]==sha256((cs.HERE/script).read_bytes()).hexdigest()
    a=defaultdict(dict)
    for j,src,k,c in data["components"]:a[src,tuple(k)][j]=int(c)
    return a,int(data["denominator"])

def metric(a):
    # Nine times the transpose of the trace-reversing metric pole, in raised Witt components.
    H=defaultdict(lambda:defaultdict(int))
    for (src,key),row in a.items():
        if src>0:continue
        i,j=B.sym_indices(src)
        out=B.sym(r.dual(i),r.dual(j));w=18 if i==j else 9
        for m,c in row.items():H[out,key][m]+=w*c
        if i==r.dual(j):
            for b in range(11):
                if b<=r.dual(b):
                    z=H[B.sym(b,r.dual(b)),key]
                    for m,c in row.items():z[m]-=2*c
    return {k:r.clean(v) for k,v in H.items() if r.clean(v)}

def a_metric(A,da):
    single,twice=met.inputs();reads,den=met.build(single,twice);num=0
    for src,ax in reads.items():
        for a,row in ax.items():
            z=A.get((src,() if a==-1 else (a,)),{})
            num+=sum(c*z.get(m,0) for m,c in row.items())
    return Q(num,da*den)

@lru_cache(maxsize=None)
def moved_c(src,ax,Y):
    F=ct.exterior({1<<ax:-1},dict(Y))
    return tuple(fc.fluxvar(F,fc.tensor(src)).items())

def b_metric(A,da,H,db):
    W=defaultdict(int)
    for (src,key),row in H.items():
        if len(key)>1:continue
        for j,c in row.items():
            for m in range(32):
                Y=met.susy(j,m) # Four times delta C
                if not Y:continue
                for ax in key or axes:
                    for f,b in moved_c(src,ax,Y):
                        W[m,-1 if key else ax,f]+=c*b
    num=0
    for (m,tag,f),w in W.items():
        if not w:continue
        for ax in axes:
            for src,c in B.interior(ax,B.items(f)):
                key=(ax,) if tag==-1 else tuple(sorted((ax,tag)))
                num+=w*c*A.get((src,key),{}).get(m,0)
    return Q(num,8*da*db)

@lru_cache(maxsize=None)
def ehkernel():
    # In the rank-one polynomial each u_i occurs twice. Polarize those slots into the metric H_i.
    assert sha256(gravfile.read_bytes()).hexdigest()==gravpin
    code=runpy.run_path(str(gravfile))
    terms=code["conserved"](code["cubic"]()[1])
    ids={"u1":0,"u2":1,"u3":2,"p1":3,"p2":4}
    Z=defaultdict(int)
    for word,coeff in terms.items():
        parts=[(ids[a],ids[b]) for a,b in word]; c=8*coeff;assert c.denominator==1
        choices=[tuple(a for a in range(11) if (x<3 or a in axes) and (y<3 or r.dual(a) in axes)) for x,y in parts]
        for assigned in product(*choices):
            idx=[[] for _ in range(5)]
            for (x,y),a in zip(parts,assigned):
                idx[x].append(a);idx[y].append(r.dual(a))
            a,b,v=(B.sym(*t) for t in idx[:3])
            Z[a,b,v,tuple(sorted(idx[3])),tuple(sorted(idx[4]))]+=int(c)
    Z=r.clean(Z)
    mom=[tuple((j+i*2)%9-3 if j in axes else 0 for j in range(11)) for i in range(2)]
    pol=[tuple((i*7+j*3+j*i)%11-4 for j in range(11)) for i in range(3)]
    data={"p1":mom[0],"p2":mom[1],**{"u"+str(i+1):v for i,v in enumerate(pol)}}
    def pairing(a,b):return sum(data[a][i]*data[b][r.dual(i)] for i in range(11))
    val=8*sum(c*prod(pairing(*k) for k in w) for w,c in terms.items())
    def value(m,src):
        i,j=B.sym_indices(src);return pol[m][i]*pol[m][j]
    chk=sum(c*value(0,a)*value(1,b)*value(2,v)*prod(mom[0][i] for i in l)*prod(mom[1][i] for i in rr) for (a,b,v,l,rr),c in Z.items())
    assert val==chk and val
    print("Einstein off-shell component terms",len(Z),"polarization control",chk,flush=True)
    return Z

@lru_cache(maxsize=None)
def susyh(m,j):
    v,k=divmod(j,32)
    return tuple((B.sym(v,a.bit_length()-1),c*(1+int(v==a.bit_length()-1))) for a,c in hp.bil(m,k)[0].items())

def einstein(A,da,H,db):
    AH=metric(A);YB=defaultdict(lambda:defaultdict(int))
    for (b,key),row in H.items():
        for j,c in row.items():
            for m in range(32):
                for v,k in susyh(m,j):YB[b,v,key][m]+=c*k
    num=0
    for (a,b,v,l,rr),c in ehkernel().items():
        x=AH.get((a,l));y=YB.get((b,v,rr))
        if x and y:num+=c*sum(k*y.get(m,0) for m,k in x.items())
    return Q(num,8*4*9*da*db)

def main():
    if "--kernel" in sys.argv:ehkernel();return
    A,da=moments("hard-first-rigid-moments.json","hard_rigid_moments.py")
    if "--a" in sys.argv:
        print("A metric and B form",a_metric(A,da),flush=True);return
    X,db=moments("hard-first-mixed-metric.json","hard_mixed_metric_moments.py")
    H=metric(X);db*=9
    c=-Q(165693516539,28443289190400)
    a=a_metric(A,da);print("A metric and B form",a,flush=True)
    b=b_metric(A,da,H,db);print("A form and B metric",b,flush=True)
    e=einstein(A,da,H,db);print("three metric",e,flush=True)
    print("two forms, mixed plus reversed mixed, Einstein",c,a+b,e,"total",a+b+c+e,flush=True)
if __name__=="__main__":main()
