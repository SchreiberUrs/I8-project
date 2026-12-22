"""Independent exact controls on new, small integer momentum frames."""
from itertools import combinations
from fractions import Fraction as F
from math import prod
import ctypes as ct
import json,struct,time,zipfile
from pathlib import Path
import numpy as np
from classical_rows import setup,Evaluator
from classical_cochains import guard,AREA,ARCH,BASE,RUN,save
from classical_five import UNIT,raw,parity,cofactor,dot,open_quintic

def sample(n,nform,seed):
    rng=np.random.default_rng(seed)
    while True:
        h=rng.integers(-2,3,(n,5),dtype=np.int64);h[-1]=-h[:-1].sum(axis=0)
        if all(row.any() for row in h):break
    p=rng.integers(-2,3,(n,5),dtype=np.int64)
    for i in range(nform,n):
        t=int(np.flatnonzero(h[i])[0])
        p[i]=p[i]*h[i,t]-int(p[i]@h[i])*UNIT[t]
    return list(h[:nform]),list(p[:nform]),list(h[nform:]),list(p[nform:])

def seven(ev,hf,pf,hv,xv):
    b=len(hf)
    return F(ev[b].one(hv+hf,xv,pf),ev[b].den)

def charge_check(ev):
    results=[]
    for forms in (0,2,4,6):
        h,a,k,x=sample(7,forms,7364+forms)
        nonzero=[0,0];checked=0
        for l,m in combinations(range(5),2):
            u,v=UNIT[l],UNIT[m];up=F(0);lo=F(0)
            for i in range(len(k)):
                pol=dot(x[i],v)*u-dot(x[i],u)*v
                if pol.any():
                    up+=(-1)**(i+1)*seven(ev,h+[k[i]],a+[pol],k[:i]+k[i+1:],x[:i]+x[i+1:])
            for i in range(forms):
                z=cofactor([u,v,h[i],a[i]])
                if z.any():
                    lo+=seven(ev,h[:i]+h[i+1:],a[:i]+a[i+1:],[h[i]]+k,[z]+x)
            assert up+lo==0,(forms,l,m,up,lo)
            nonzero[0]+=int(up!=0);nonzero[1]+=int(lo!=0)
            checked+=1
        results.append(dict(forms=forms,axes=checked,separate_nonzero=nonzero))
        print('direct Ward',results[-1],flush=True)
    return results

def four_open(ks,xs):
    reads=[np.stack([dot(x,h) for h in ks],axis=-1) for x in xs]
    from classical_five import determinants
    return determinants(reads)*cofactor(ks)
def rooted(ev):
    # Object integers for freely contracting the two quintics, with no fixed-width intermediates.
    h,a,k,x=sample(8,1,1234)
    d=F(0)
    for i,j in combinations(range(7),2):
        keep=[v for v in range(7) if v not in (i,j)]
        u=dot(x[i],k[j])*x[j]-dot(x[j],k[i])*x[i]
        d+=(-1)**(i+j-1)*seven(ev,h,a,[k[i]+k[j]]+[k[t] for t in keep],[u]+[x[t] for t in keep])
    for i in range(7):
        u=dot(x[i],h[0])*a[0]-dot(x[i],a[0])*h[0]
        d+=(-1)**i*seven(ev,[k[i]+h[0]],[u],k[:i]+k[i+1:],x[:i]+x[i+1:])
    k=[v.astype(object) for v in k];x=[v.astype(object) for v in x]
    y=0
    for sub in combinations(range(7),4):
        I=list(sub);rest=[i for i in range(7) if i not in I]
        a1=[k[i] for i in I];a2=[x[i] for i in I]
        inner=four_open(a1,a2)
        outer=four_open([sum(a1)]+[k[i] for i in rest],[inner]+[x[i] for i in rest])
        y+=parity(I+rest)*dot(outer,a[0].astype(object))
    assert y and d+int(y)==0,(d,y)
    print('independent rooted scale exact',d,flush=True)
    return dict(delta=str(d),source=str(y))

def graph_receipt(z):
    # Widen the archive's coefficients before comparing every emitted graph word.
    # The sums in bincount are signed unit counts, all exactly representable in binary64.
    src=z.read(BASE+'graphs.py').decode('utf-8-sig')
    old='coeff=np.bincount(inv,weights=sg).astype(np.int16)'
    assert src.count(old)==1
    src=src.replace(old,'coeff=np.bincount(inv,weights=sg).astype(np.int64)\n    assert abs(coeff).max() <= 32767')
    ns={'__file__':'archive_graphs.py','__name__':'checked_graphs'}
    exec(compile(src,'archive_graphs.py','exec'),ns)
    table=json.loads((AREA/'outbox/CLASSICAL-COCHAINS.json').read_text())
    out={}
    for b in (1,3,5,7):
        buf=z.read(BASE+f'basis-7-{b}-29.bin');ng,stride=struct.unpack_from('<ii',buf);off=8
        for g in table['seven'][str(b)]['graphs']:
            guard()
            words=ns['compile_graph'](7,b,g)
            num=struct.unpack_from('<i',buf,off)[0];off+=4
            assert words.shape==(num,stride)
            data=words.astype('<i2').tobytes()
            assert buf[off:off+len(data)]==data;off+=len(data)
        assert off==len(buf)
        out[b]=ng;print('packed orbit sums rebuilt',b,ng,flush=True)
    return out

if __name__=='__main__':
    import sys
    guard();tm=time.process_time()
    if sys.argv[1:] == ['graphs']:
        with zipfile.ZipFile(ARCH) as z:r=graph_receipt(z)
        save(RUN/'graph-controls.json',dict(blocks=r,cpu_seconds=time.process_time()-tm))
    else:
        _,_,ev=setup()
        table=json.loads((AREA/'outbox/CLASSICAL-COCHAINS.json').read_text())
        with zipfile.ZipFile(ARCH) as z:
            for b in (1,3):ev[b]=Evaluator(ev[5].lib,z,table,b)
        from classical_five import symmetry_certificate
        sym=symmetry_certificate();r=charge_check(ev);root=rooted(ev)
        save(RUN/'direct-controls.json',dict(quintic_symmetry=sym,ward=r,rooted=root,cpu_seconds=time.process_time()-tm))
