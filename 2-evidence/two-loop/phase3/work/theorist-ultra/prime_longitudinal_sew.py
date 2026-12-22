"""Recover the normal projection of the full once-marked CJS line at prime eleven using only its gauge parameter."""
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations,combinations_with_replacement,permutations
from pathlib import Path
from hashlib import sha256
import json,sys
import numpy as np
import hard_pauli as hp
import passive_flux as phys
r,B,s,ct=phys.r,phys.B,phys.s,phys.ct
HERE=Path(__file__).resolve().parent
P=11
E=phys.E
REF=tuple(F(i==4) for i in range(11))
D=B.sym(4,9)
C3=[B.wedge(I)[0] for I in combinations(E,3)]
H=[B.sym(i,j) for i,j in combinations_with_replacement(E,2)]
BOS=C3+H+[D]
C4=[B.wedge(I)[0] for I in combinations(range(11),4)]
I4={f:i for i,f in enumerate(C4)}
ZERO=(0,0,0,0)
ONE=tuple(tuple(int(i==j) for j in range(4)) for i in range(4))
def add(a,b):return tuple(x+y for x,y in zip(a,b))
QUAD=(ZERO,*ONE,*(add(ONE[i],ONE[j]) for i,j in combinations_with_replacement(range(4),2)))
LIN=(ZERO,*ONE)

def red(x):
    f=F(x)
    return f.numerator*pow(f.denominator,-1,P)%P

def spin(z,mu):
    return {j%32:c for j,c in z.items() if j//32==mu}

def gm(i,z):return ct.gamma({1<<i:1},z)
def proj(z):return {m:c for m,c in z.items() if m&16}

def leak_matrix(psi):
    tr=s.add(*((1,gm(i,spin(psi,i))) for i in E))
    axial=proj(spin(psi,9))
    out=np.zeros((32,len(BOS)),dtype=np.int64)
    for col,C in enumerate(C3):
        I=B.items(C)
        interior=s.add(*((1,ct.gamma(dict(B.interior(i,I)),spin(psi,i))) for i in E))
        a=s.add((F(1,6),gm(4,interior)),(-F(1,12),gm(4,ct.gamma({C:1},tr))),
                (F(1,2),ct.gamma({C:1},axial)))
        for k,x in a.items():out[k,col]=red(x)
    trace=s.add((-F(1,4),gm(4,tr)),(F(1,2),axial))
    for k,x in trace.items():out[k,-1]=red(x)
    return out

def base_fields(h,fields,labels):
    T={};G={}
    for label in labels:
        kind,ff,fd=fields[label]
        if kind:continue
        flux={j:F(c,fd) for j,c in ff}
        a=np.zeros((len(BOS),len(BOS)),dtype=np.int64)
        for j,z in enumerate(BOS):
            raw=phys.s.bos({z:F(1)},flux,REF,REF)
            for i,k in enumerate(BOS):
                a[i,j]=red(raw.get(k,0))
        T[label]=a
        g=np.zeros((32,32),dtype=np.int64)
        for j in range(32):
            for i,c in gm(4,ct.gamma(flux,{j:F(1)})).items():g[i,j]=red(c/12)
        G[label]=g
    return T,G

def in_matrix(p):
    out=np.zeros((len(C3),len(C4)),dtype=np.int64)
    for ijk in combinations(range(11),3):
        k=B.wedge(ijk)[0]
        z=phys.screen(phys.move({k:F(1)},p,-1,False),False)
        if not z:continue
        lo,sg=B.lowered(k)
        for a,x in enumerate(p):
            if not x:continue
            f,b=B.wedge((a,)+B.items(lo))
            if b:
                col=I4[f]
                for j,c in z.items():out[C3.index(j),col]+=red(sg*b*x*c)
    return out%P

def out_matrix(p):
    base=np.eye(32,dtype=np.int64)
    w={1<<i:x for i,x in enumerate(p[:4]) if x}
    for j in range(32):
        for i,c in ct.gamma(w,gm(9,{j:F(1)})).items():base[i,j]+=red(F(c,2))
    return base%P

def coeffs(samples):
    out={ZERO:samples[ZERO]}
    for i,x in enumerate(ONE):
        out[add(x,x)]=(samples[add(x,x)]-2*samples[x]+samples[ZERO])*6%P
        out[x]=(samples[x]-samples[ZERO]-out[add(x,x)])%P
        for y in ONE[:i]:
            out[add(x,y)]=(samples[add(x,y)]-samples[x]-samples[y]+samples[ZERO])%P
    return out

def moments(h,o):
    union={add(add(x,b),c) for x in LIN for b in QUAD for c in QUAD}
    ms=dict.fromkeys(union,0)
    for point,weight in hp.rule(3):
        w=red(11*weight)
        if w==0:continue
        fac=pow(sum(point),-1,P)
        a=dict(hp.raw.route(h,o,point)[0])
        y=[a.get(i,0)*fac%P for i in range(5)]
        powers=[[pow(val,j,P) for j in range(7)] for val in y]
        for k in ms:
            ms[k]=(ms[k]+w*powers[4][6-sum(k)]*powers[0][k[0]]*powers[1][k[1]]*
                   powers[2][k[2]]*powers[3][k[3]])%P
    return ms

def main():
    h,fields=hp.raw.prepare(0,0,0)
    t,X,xd=fields[9];psi={j:F(c,xd) for j,c in X}
    T,G=base_fields(h,fields,hp.D)
    ins={};xs={};outs={}
    for a in QUAD:
        p=tuple(map(F,(*a,1,0,0,0,0,0,0)))
        ins[a]=in_matrix(p)
        xs[a]=leak_matrix(phys.move(psi,p,-1,True))
        if a in LIN:outs[a]=out_matrix(p)
    ins=coeffs(ins); xs=coeffs(xs)
    for e in ONE:outs[e]=(outs[e]-outs[ZERO])%P
    data=json.loads((HERE/'hard-first-marked.json').read_text())
    target=np.zeros((32,len(C4)),dtype=np.int64)
    for j,k,x in data['components']:
        if j//32==10:target[j%32,I4[k]]=red(11*F(x))
    result=np.zeros_like(target); live=0
    for o in permutations(hp.D):
        if (HERE/'STOP').exists():raise SystemExit('STOP')
        d=o.index(9)
        if d>2:continue
        g=np.eye(32,dtype=np.int64)
        for label in o[:d]:g=g@G[label]%P
        if not g.any():continue
        b=np.eye(len(BOS),dtype=np.int64)[:,:len(C3)]
        for label in reversed(o[d+1:]):b=T[label]@b%P
        if not b.any():continue
        live+=1
        mats=np.stack([(outs[e]@g@xs[a]@b%P).reshape(-1) for e in LIN for a in QUAD])
        m=moments(h,o)
        weights=np.array([[m[add(add(e,a),c)] for e in LIN for a in QUAD] for c in QUAD])
        # These small nonnegative modular lifts have exact double dot products (< 2^53).
        blocks=np.rint(weights.astype(float)@mats.astype(float)).astype(np.int64).reshape(len(QUAD),32,len(C3))%P
        for block,c in zip(blocks,QUAD):
            result=(result+block@ins[c])%P
    mismatch=np.argwhere(result!=target)
    print('live',live,'nonzero expected',np.count_nonzero(target),'observed',np.count_nonzero(result),'mismatches',len(mismatch),flush=True)
    if len(mismatch):
        print([(int(i),C4[j],int(result[i,j]),int(target[i,j])) for i,j in mismatch[:14]])
        raise AssertionError('normal projection')
    receipt=dict(prime=P,allowed_orders=72,nonzero_operator_orders=live,entries=int(result.size),
                 nonzero=int(np.count_nonzero(result)),result_sha256=sha256(result.astype('uint8').tobytes()).hexdigest(),
                 inputs={f.name:sha256(f.read_bytes()).hexdigest() for f in
                         (Path(__file__),HERE/'prime_mixed_gauge.py',HERE/'hard-first-marked.json',
                          HERE/'passive_flux.py',HERE/'hard_raw_line.py')})
    print(json.dumps(receipt,indent=2))
    if '--save' in sys.argv:
        (HERE/'prime-longitudinal-sew.json').write_text(json.dumps(receipt,indent=2)+'\n',encoding='ascii')
if __name__=='__main__':main()
