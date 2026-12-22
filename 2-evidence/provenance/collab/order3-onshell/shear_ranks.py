"""Witnesses for surjectivity onto total degree +1 of the marked H6 shear calculation.

Invariant test polynomials consist of determinants of three transverse rows and
traces of adjoint words. Couple plane indices by epsilon, leaving w highest indices.
At most one matrix or one mixed row carries the distinguished mark.
"""
from collections import defaultdict
from functools import cache
from itertools import permutations, product
from math import prod
from pathlib import Path
from random import Random
import json
import sys
from rooted_character import g, distinguished_soft

P=1009
HERE=Path(__file__).resolve().parent
perms=[(p,(-1)**sum(i>j for k,i in enumerate(p) for j in p[k+1:])) for p in permutations(range(3))]
def signed_union(a,b):
    if a&b:return 0,0
    return a|b,(-1)**sum((a>>(i+1)).bit_count() for i in range(6) if b>>i&1)
def wedge(f,g):
    result=defaultdict(int)
    for a,v in f.items():
        for b,t in g.items():
            m,s=signed_union(a,b)
            if s:result[m]+=s*v*t
    return {m:v%P for m,v in result.items() if v%P}

class Sample:
    def __init__(self,rng):
        a,b=rng.sample(range(1,80),2)
        self.l=(a,b,-a-b)
        self.M=[[rng.randrange(P) for i in range(3)] for u in range(2)]
        self.R=[[rng.randrange(P) for i in range(3)] for u in range(2)]
        self.B=[[rng.randrange(P) for j in range(3)] for i in range(3)]
        self.B[2][2]=-self.B[0][0]-self.B[1][1]
    @cache
    def row(self,spec):
        u,kind,left,with_B,right=spec
        vals=[]
        for j in range(3):
            h=defaultdict(int)
            for i in range(3):
                c=(self.B[i][j] if with_B else int(i==j))*self.l[i]**left*self.l[j]**right
                if kind=="theta":h[1<<(3*u+i)]+=c
                else:h[0]+=c*(self.R if kind=="R" else self.M)[u][i]
            vals.append({m:v%P for m,v in h.items() if v%P})
        return vals
    @cache
    def determinant(self,rows):
        vals=[self.row(row) for row in rows]
        out=defaultdict(int)
        for perm,sgn in perms:
            f={0:sgn}
            for v,j in zip(vals,perm):f=wedge(f,v[j])
            for m,z in f.items():out[m]+=z
        return {m:z%P for m,z in out.items() if z%P}
    def evaluate(self,rows,traces):
        scale=1
        for degree,marked in traces:
            scale*=sum(l**(degree-int(marked))*(self.B[i][i] if marked else 1)
                       for i,l in enumerate(self.l))
        f={0:scale%P}
        for i in range(0,len(rows),3):
            f=wedge(f,self.determinant(tuple(rows[i:i+3])))
        return f

@cache
def exponent_choices(k,d):
    return [(e,[2]*a+[3]*b) for e in product(range(min(3,d)+1),repeat=k)
            for b in range(1+max(0,(d-sum(e))//3))
            if d-sum(e)-3*b>=0 and (d-sum(e)-3*b)%2==0
            for a in [(d-sum(e)-3*b)//2]]

def generator(rng,k,p,d,w,mark):
    exp,tr=rng.choice(exponent_choices(k,d))
    order=rng.sample(range(k),k)
    pairs=list(zip(order[w::2],order[w+1::2]))
    odd=rng.sample(range(k),p)
    rows=[["theta" if i in odd else "M",n,False,0] for i,n in enumerate(exp)]
    traces=[[v,False] for v in tr]
    if mark=="soft":
        choices=[("M",i,0) for i in range(k) if i not in odd]
        choices += [("A",i,r) for i,v in enumerate(exp) for r in range(v)]
        choices += [("trace",i,0) for i in range(len(traces))]
        if not choices:return None
        typ,i,r=rng.choice(choices)
        if typ=="M":rows[i][0]="R"
        elif typ=="A":rows[i][1:]=[r,True,exp[i]-r-1]
        else:traces[i][1]=True
    return dict(rows=rows,traces=traces,pairs=pairs)


def derivative(spec,points):
    pairs=spec["pairs"]; seed=spec["rows"]
    out=defaultdict(int)
    for bits in product(range(2),repeat=len(pairs)):
        u=[0]*len(seed)
        for (i,j),b in zip(pairs,bits):u[i],u[j]=b,1-b
        rows=[(u[i],*r) for i,r in enumerate(seed)]
        for j,(v,kind,left,has_B,right) in enumerate(rows):
            if kind=="theta":continue
            derived=rows.copy()
            if kind=="R":
                assert not has_B
                derived[j]=(v,"theta",0,True,left+right)
            else:derived[j]=(v,"theta",left+1,has_B,right)
            sg=(-1)**(sum(bits)+sum(r[1]=="theta" for r in rows[:j]))
            for i,pt in enumerate(points):
                for mask,a in pt.evaluate(derived,spec["traces"]).items():
                    out[64*i+mask]+=sg*a
    return {i:a%P for i,a in out.items() if a%P}


def insert(basis,col):
    for i,b in sorted(basis.items()):
        a=col.get(i,0)
        if a:
            for j,x in b.items():col[j]=(col.get(j,0)-a*x)%P
    col={i:a for i,a in col.items() if a}
    if not col:return False
    i=min(col);scale=pow(col[i],-1,P)
    basis[i]={j:a*scale%P for j,a in col.items()}
    return True


def run():
    data=json.loads((HERE/"rooted-character.json").read_bytes())
    cases=[]; total=0
    for rec in data["terms"]:
        p=-rec["ell"];k=rec["k"];d=9-rec["j"]-k+p
        if not 0<=p<6 or not rec["dims"][p+1]:continue
        mark=rec["mark"]
        target=(g.soft if mark=="hard" else distinguished_soft)(p+1,d+1,k)
        for weight,multiplicity in rec["hard"].items():
            w=int(weight); goal=target.get(w,0)
            if not goal:continue
            rng=Random(738213)
            points=[Sample(rng) for _ in range(7)]
            basis={};specs=[]
            for attempt in range(7000):
                s=generator(rng,k,p,d,w,mark)
                if s and insert(basis,derivative(s,points)):specs.append(s)
                if len(basis)==goal:break
            print(mark,k,p,d,w,"rank",len(basis),"of",goal,flush=True)
            total+=multiplicity*len(basis)
            cases.append(dict(mark=mark,k=k,p=p,d=d,w=w,goal=goal,hard=multiplicity,
                              rank=len(basis),attempts=attempt+1,specs=specs,pivots=sorted(basis)))
    receipt=dict(prime=P,sample_seed=738213,cases=cases,outgoing=total,
                 raw_ceiling=data["raw_ceiling"],upper=data["raw_ceiling"]-total)
    (HERE/"rooted-shear.json").write_text(json.dumps(receipt,indent=2))
    print("total outgoing",total,"of",data["totals"]["1"])
if __name__=="__main__":run()

