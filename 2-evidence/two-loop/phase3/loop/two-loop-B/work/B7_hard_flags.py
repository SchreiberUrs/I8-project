"""Exact hard S3 and equal-soft S2 determining flags in physical covector coordinates."""
from itertools import permutations,product
from math import prod
from pathlib import Path
from hashlib import sha256
import json
from B5_soft_tate_weights import nmod_mat
from flint import fmpz_mat
W=Path(__file__).resolve().parent
def projected(degrees,pairs,parity=0):
    exps=list(product(*(range(i+1) for i in degrees)))
    out=[0]*len(exps)
    for p in permutations(range(3)):
        sign=(-1)**sum(i>j for a,i in enumerate(p) for j in p[a+1:])
        for sw in range(2 if parity else 1):
            ray=list(pairs)
            if sw:ray[-2:]=ray[-2:][::-1]
            vals=[(a,b,-a-b) for a,b in ray]
            for n,e in enumerate(exps):
                out[n]+=sign*(parity if sw else 1)*prod(u[p[0]]**i*u[p[1]]**(k-i) for u,i,k in zip(vals,e,degrees))
    return out
def determining(degrees,parity,count):
    from random import Random
    rng=Random(10017);rows=[];flags=[]
    for n in range(100):
        # Covectors are represented by their values on the first two hard legs.
        # Nonzero rays avoid axes of the hard triple unless diagnostics require one.
        dirs=[]
        while len(dirs)<len(degrees):
            a=rng.randint(-5,5);b=rng.randint(-5,5)
            if a*b*(a+b) and all(a*y!=b*x for x,y in dirs):dirs.append((a,b))
        v=projected(degrees,dirs,parity)
        if fmpz_mat(rows+[v]).rank()>len(rows):rows.append(v);flags.append(dirs)
        if len(rows)==count:break
    assert len(rows)==count
    jx=[]
    for j in range(len(rows[0])):
        a=fmpz_mat([[r[i] for i in jx+[j]] for r in rows])
        if a.rank()>len(jx):jx.append(j)
        if len(jx)==count:break
    m=fmpz_mat([[r[i] for i in jx] for r in rows])
    return dict(degrees=degrees,parity=parity,flags=flags,monomials=list(product(*(range(i+1) for i in degrees))),rows=rows,pivots=jx,determinant=str(m.det()))
def count(degrees,parity):
    from B5_soft_minimal_bose_char import symtrace
    cor=0
    for order,times,hard in ((1,1,1),(2,3,-1),(3,2,1)):
        c=prod(symtrace(i,1,order) for i in degrees)
        if parity:c+=parity*prod(symtrace(i,1,order) for i in degrees[:-2])*symtrace(degrees[-1],2,order)
        cor+=times*hard*c
    n=6*(2 if parity else 1);assert cor%n==0;return cor//n
def run():
    cfg=[('3111/1+', (3,2,2),1),('3111/1-',(3,2,2),-1),('3321/1',(3,1),0),('3321/2',(2,2),0),
         ('3210/2',(2,2,3),0),('3210/1',(1,3,3),0),('3210/0',(1,2,4),0),('3330/new high',(1,3),0)]
    doc={k:determining(d,p,count(d,p)) for k,d,p in cfg}
    doc['convention']='hard (1,0),(0,1),(-1,-1); each pair (u,v) gives the values of a longitudinal covector on hard legs 0 and 1. Representing it as det(r,p) gives r=(v,-u). Hard transpositions act with the additional determinant sign. For 3111 the raised low is first and the two unraised lows are exchanged. For 3321 the raised low is first; both high k3 slots have degree zero.'
    out=W/'B7-hard-flags.json';out.write_text(json.dumps(doc,indent=1)+'\n')
    print([(k,len(doc[k]['flags'])) for k,_,_ in cfg],sha256(out.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':run()
