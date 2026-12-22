"""A second middle-slot connecting map, with the true one-particle quotients."""
from B7_middle_velocity import ROOT, mod, masks, mapped, Q, fmpz_mat
from B7_hard_flags import fmpz_mat
from flint import fmpq_mat
from collections import defaultdict, Counter
from functools import cache
from hashlib import sha256
from itertools import product
from pathlib import Path
from math import lcm,gcd
import json

def rows(k,d):
    C=mod(k,d).C
    normal=masks(8,2-d) if k=='extra' else []
    deg={'extra':4,'mid':4,'large':6}[k]-d
    blocks=[(ch,w) for ch in range(7) for w in normal]+[(-1,w) for w in masks(8,deg)]
    assert len(blocks)==len(C)
    mat={}
    for (ch,w),r in zip(blocks,C.tolist()):
        u,phase=mapped(w);mat[ch,u]=[phase*c for c in r]
    return mat

@cache
def project(k,word):
    # The two unshifted high slots represent functionals on physical I.
    minimum={'mid':4,'large':6}[k]
    if word.bit_count()<minimum:return []
    if word.bit_count()>minimum:return [(word,Q(1))]
    return projectors(k)[word]

@cache
def projectors(k):
    rr=rows(k,0);mm=sorted(w for (_,w) in rr)
    T=fmpq_mat([rr[-1,w] for w in mm]);P=T*(T.transpose()*T).inv()*T.transpose()
    return {w:[(u,Q(int(i==j))-Q(str(P[i,j]))) for i,u in enumerate(mm) if P[i,j]!=int(i==j)] for j,w in enumerate(mm)}

def project_high(v):
    out=defaultdict(Q)
    for (a,b,w),x in v.items():
        c=(w>>16)&255;d=(w>>24)&255
        for (cc,y),(dd,z) in product(project('mid',c),project('large',d)):
            out[a,b,(w&65535)+(cc<<16)+(dd<<24)]+=x*y*z
    return {k:c for k,c in out.items() if c}

def delta(v,i):
    out=defaultdict(int)
    for (a,b,w),x in v.items():
        for j in range(4):
            h=1<<(i+8*j)
            if not w&h:continue
            u=w^h
            if ((u>>16)&255).bit_count()<4 or (u>>24).bit_count()<6:continue
            out[a,b,u]+=x*(-1 if (w&(h-1)).bit_count()%2 else 1)
    return {k:c for k,c in out.items() if c}

@cache
def liftdata(deg):
    rr=rows('extra',4-deg);yy=sorted(w for c,w in rr if c==-1);zz=sorted((c,w) for c,w in rr if c!=-1)
    T=fmpq_mat([rr[-1,w] for w in yy]);R=(T.transpose()*T).inv()*T.transpose()
    L=fmpq_mat([rr[k] for k in zz])*R
    return {w:[(c,u,Q(str(L[i,j]))) for i,(c,u) in enumerate(zz) if L[i,j]] for j,w in enumerate(yy)},T*R,yy

def lift_middle(v):
    out=defaultdict(Q,v);blocks=defaultdict(dict)
    for (a,b,w),x in v.items():
        assert b==-1
        t=(w>>8)&255;n=t.bit_count();assert n<=4
        if n<=2:continue
        k=w^(t<<8);blocks[a,k,n][t]=x
        for c,u,z in liftdata(n)[0][t]:out[a,c,k+(u<<8)]+=x*z
    for (_,_,n),v0 in blocks.items():
        _,P,mm=liftdata(n);x=fmpq_mat([[str(v0.get(m,0))] for m in mm]);assert P*x==x
    return {k:v for k,v in out.items() if v}

def run():
    p=ROOT/'B7-3222-velocity.json';s=json.loads(p.read_bytes())['rows'][0]
    v={(-1,-1,w):x for w,x in s['y']};v.update({(a,-1,w):x for a,w,x in s['z']})
    for i in range(8):
        v=delta(v,i)
        print('norm',i,len(v),flush=True)
    v=project_high(v);assert v
    assert all(not project_high(delta(v,i)) for i in range(8))
    x=lift_middle(v)
    ob=[project_high(delta(x,i)) for i in range(8)]
    assert all(b!=-1 and w&65280==0 for t in ob for a,b,w in t),[(i,next(iter(t))) for i,t in enumerate(ob) if t]
    assert all(not project_high(delta(ob[i],i)) for i in range(8))
    entries=[[i,a,b,w,str(c)] for i,t in enumerate(ob) for (a,b,w),c in sorted(t.items())]
    dest=ROOT/'B7-3222-second-obstruction.json'
    doc=dict(double_shifted_terms=[[a,w,str(c)] for (a,b,w),c in sorted(v.items())],
             lifted_terms=len(x),obstruction=entries,inputs={f.name:sha256(f.read_bytes()).hexdigest() for f in (p,Path(__file__),ROOT/'B7_3222_dual.py')})
    dest.write_text(json.dumps(doc,separators=(',',':'))+'\n')
    print('double shift',len(v),'lift',len(x),'obstruction',len(entries),sha256(dest.read_bytes()).hexdigest(),flush=True)

if __name__=='__main__':run()
