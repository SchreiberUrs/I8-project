"""Exact ten-leg sewing from the independently normalized five- and seven-leg coefficients."""
import ctypes as ct
from functools import lru_cache
from itertools import combinations,permutations
from fractions import Fraction as F
from math import prod,gcd,comb
import sys,time
import numpy as np
from classical_cochains import AREA,WORK,ARCH,BASE,RUN,guard,load,save,sha
from classical_five import parity
import json,zipfile

def ptr(x):return x.ctypes.data_as(ct.c_void_p)
@lru_cache(None)
def omap(n):
    lens=[1];prev={():0};ix=[];pr=[]
    for k in range(1,6):
        sets=list(combinations(range(n),k));lens.append(len(sets))
        for s in sets:
            ix.extend(s);pr.extend(prev[s[:j]+s[j+1:]] for j in range(k))
        prev={s:i for i,s in enumerate(sets)}
    return [np.array(x,dtype=np.int32) for x in (lens,ix,pr)]

class Evaluator:
    def __init__(self,lib,z,table,b):
        self.b=b;self.lib=lib
        buf=z.read(BASE+f'basis-7-{b}-29.bin')
        q=table['seven'][str(b)]
        assert sha(buf)==q['packed_word_sha256']
        self.num=q['numerator'];self.den=q['denominator']
        self.ng,self.stride=np.frombuffer(buf,'<i4',2).tolist()
        assert self.ng==len(self.num) and self.stride==(19-b)//2
        start=[0];pieces=[];ends=[];off=8
        for j in range(self.ng):
            count=int(np.frombuffer(buf,'<i4',1,off)[0]);off+=4
            m=np.frombuffer(buf,'<i2',count*self.stride,off).reshape(count,self.stride);off+=count*self.stride*2
            # Sort commutative factors, and group terms by their first factor for zero elimination.
            m=m.copy();m[:,1:].sort(axis=1)
            m=m[np.argsort(m[:,1],kind='stable')]
            if not self.num[j]:m=m[:0]
            pieces.append(m);size=len(m)
            if size:
                breaks=np.r_[0,np.flatnonzero(m[1:,1]!=m[:-1,1])+1,size]
                ends.extend(np.repeat(breaks[1:]+start[-1],np.diff(breaks)).tolist())
            start.append(start[-1]+size)
        assert off==len(buf)
        self.words=np.ascontiguousarray(np.vstack(pieces),dtype=np.int16)
        self.start=np.array(start,dtype=np.int32);self.ends=np.array(ends,dtype=np.int32)
        self.n=7+b;self.nv=7-b
        self.fcount=comb(self.n,5)+self.nv*self.n
        assert self.words[:,1:].min()>=0 and self.words[:,1:].max()<self.fcount
        self.sizes,self.ix,self.prev=omap(self.n)
        self.f=np.empty(self.fcount,dtype=np.int64);self.ans=np.empty(self.ng,dtype=np.int64)
        self.flag=np.empty(self.ng,dtype=np.uint8);self.calls=0;self.bigfallback=0

    def one(self,h,pv,pf):
        cols=np.ascontiguousarray([*h,*pf],dtype=np.int64)
        vec=np.ascontiguousarray(pv,dtype=np.int64).reshape(self.nv,5)
        inputs=[ptr(a) for a in (cols,vec,self.sizes,self.ix,self.prev,self.f)]
        err=self.lib.features(self.n,self.nv,*inputs)
        if err:
            # In this finite fixture an unrepresentable feature requires a wider feature path.
            raise ArithmeticError('int64 feature overflow')
        self.lib.graphs(self.ng,self.stride,*[ptr(a) for a in (self.start,self.ends,self.words,self.f,self.ans,self.flag)])
        total=sum(self.num[j]*int(self.ans[j]) for j in np.flatnonzero(self.ans) if not self.flag[j])
        for j in np.flatnonzero(self.flag):
            self.bigfallback+=1
            value=sum(int(t[0])*prod(int(self.f[i]) for i in t[1:]) for t in self.words[self.start[j]:self.start[j+1]])
            total+=self.num[j]*value
        self.calls+=1
        return total

@lru_cache(None)
def opening_data(ht):
    h=np.array(ht,dtype=np.int64)
    n=np.zeros(5,dtype=np.int64);e=np.eye(5,dtype=np.int64)
    for p in permutations(range(5)):
        n[p[4]]+=parity(p)*prod(h[i,p[i]] for i in range(4))
    t={}
    for i,j in combinations(range(4),2):
        a=np.zeros((5,5,5),dtype=np.int64)
        for p in permutations(range(5)):
            a[p[1],p[3],p[4]]+=parity(p)*h[i,p[0]]*h[j,p[2]]
        t[i,j]=a
    return n,t
def open_ext(h,pol,vector):
    n,t=opening_data(tuple(tuple(map(int,r)) for r in h))
    reads=pol@n
    out=np.zeros((len(pol),5),dtype=np.int64)
    if vector:
        for i in range(3):
            a=pol[:,i,:];x=pol[:,3,:]
            u=np.sum(a*x,axis=1)[:,None]*h[i]-(x@h[i])[:,None]*a
            out+=u*np.prod(reads[:,[j for j in range(3) if j!=i]],axis=1)[:,None]
    else:
        for (i,j),tensor in t.items():
            v=np.einsum('ra,rb,abc->rc',pol[:,i],pol[:,j],tensor,optimize=False)
            out+=v*np.prod(reads[:,[k for k in range(4) if k not in (i,j)]],axis=1)[:,None]
    return out

def setup():
    guard()
    table=json.loads((AREA/'outbox/CLASSICAL-COCHAINS.json').read_text())
    assert [table['quintic'][str(b)]['sign'] for b in (1,3,5)]==[1,1,1]
    lib=ct.CDLL(str(RUN/'classical_kernel.so'))
    lib.features.argtypes=[ct.c_int,ct.c_int]+[ct.c_void_p]*6;lib.features.restype=ct.c_int
    lib.graphs.argtypes=[ct.c_int,ct.c_int]+[ct.c_void_p]*6;lib.graphs.restype=None
    with zipfile.ZipFile(ARCH) as z:ev={b:Evaluator(lib,z,table,b) for b in (5,7)}
    frames=np.load(WORK/'strategy/agent-B/stages/package-v1.1/released_tests.npy').astype(np.int64)
    n=len(frames);assert n==262 and np.all(frames[:,:,:4]==frames[0,:,:4])
    h=np.zeros((10,5),dtype=np.int64);h[:8,:4]=frames[0,:,:4];h[8,4]=1;h[9]=-h[:9].sum(axis=0)
    assert np.abs(h).max()<=4 and np.abs(frames[:,:,4:]).max()<=2
    return frames,h,ev

def batch(setup,ids):
    frames,h,ev=setup
    tm=time.process_time();nc=len(ids)*4
    num=[[[0,0] for o in range(2)] for r in ids]
    for o,(vec,form) in enumerate([(8,9),(9,8)]):
        pol=np.zeros((len(ids),4,10,5),dtype=np.int64)
        pol[:,:,:8,:4]=frames[ids,None,:,4:]
        for q in range(4):
            pol[:,q,8,q]=1;pol[:,q,9,q]=1
            if vec==9:pol[:,q,9,4]=h[9,q]
        pol=pol.reshape(nc,10,5)
        forms=list(range(8))+[form]
        for b in (5,7):
            for chosen in combinations(forms,4 if b==5 else 3):
                ext=list(chosen) if b==5 else list(chosen)+[vec]
                complement=[j for j in forms if j not in chosen]
                hh=h[ext];inner=hh.sum(axis=0)
                op=open_ext(hh,pol[:,ext,:],b==7)
                if b==5:
                    assert not (op@inner).any()
                    # Vector slot of the seven-leg polynomial is internal first.
                    hs=np.array([inner,h[vec],*h[complement]])
                else:
                    # Internal vector is first in the quintic; opening it last passes the external vector.
                    op=-op
                    hs=np.array([*h[complement],inner])
                assert not hs.sum(axis=0).any() and np.any(inner)
                for r in np.flatnonzero(np.any(op!=0,axis=1)):
                    opened=op[r]
                    if b==7:
                        k=int(np.flatnonzero(inner)[0])
                        if np.all(opened*inner[k]==inner*opened[k]):continue
                    g=gcd(*opened.tolist());assert g>0
                    u=opened//g
                    if b==5:
                        val=ev[b].one(hs,[u,pol[r,vec]],pol[r,complement])
                    else:
                        val=ev[b].one(hs,[],[*pol[r,complement],u])
                    num[r//4][o][int(b==7)]+=g*val
            guard()
    lines=[]
    for rid,row in zip(ids,num):
        parts=[[F(v,ev[b].den) for v,b in zip(pair,(5,7))] for pair in row]
        lines.append(dict(row=int(rid),parts=[[str(v) for v in pair] for pair in parts],orientations=[str(sum(p)) for p in parts]))
    out=dict(rows=lines,cpu_seconds=time.process_time()-tm,calls={b:e.calls for b,e in ev.items()},bigint_fallbacks={b:e.bigfallback for b,e in ev.items()})
    print('batch',list(ids)[:4],len(ids),'cpu',round(out['cpu_seconds'],3),'calls',out['calls'],flush=True)
    return out
if __name__=='__main__':
    ss=setup()
    ids=list(map(int,sys.argv[2:]))
    assert ids and len(ids)==len(set(ids)) and min(ids)>=0 and max(ids)<262
    result=batch(ss,ids)
    save(RUN/sys.argv[1],result)
