"""All lower polarization-weight patterns for the residual tangent tori on common momentum sites."""
from collections import defaultdict
from contextlib import nullcontext
from B19_scratch import scratch
from functools import cache
from hashlib import sha256
from itertools import combinations_with_replacement,product
from pathlib import Path
from time import perf_counter
import argparse
import io
import json
import os
import subprocess
import numpy as np
from B18_flags import WORK,publish
from B19_form_trees import A,key,parts,parent

def addv(*z):return tuple(map(sum,zip(*z)))
def vec(s,q):return tuple(s*x for x in q)
@cache
def weights(d):
    V=[(0,)*d]+[tuple((k==j)*s for k in range(d)) for j in range(d) for s in (-1,1)]
    H={vec(2,addv(*p)) for p in product(V,repeat=2)}
    C={vec(2,v) for v in product((-1,0,1),repeat=d) if sum(map(abs,v))<=3}
    S={addv(w,vec(2,v)) for w in product((-1,1),repeat=d) for v in V}
    return {k:tuple(sorted(z)) for k,z in zip('HCS',(H,C,S))}
@cache
def group(k,m,d):
    Z=defaultdict(list)
    for p in combinations_with_replacement(weights(d)[k],m):
        z=addv(*p) if p else (0,)*d
        Z[z].append(p)
    return Z
def hard(kind,d):
    H=(4,)+(0,)*(d-1);C=(2,)*d
    if kind=='form':return 'CCCC',(C,C,vec(-1,C),vec(-1,C))
    if kind=='metric':return 'HHHH',(H,H,vec(-1,H),vec(-1,H))
    if kind=='mixed':return 'HHCC',(H,vec(-1,H),C,vec(-1,C))
    raise ValueError(kind)
def cases(kind,d):
    hword,initial=hard(kind,d)
    goal=(-4,)+(0,)*(d-1)
    for extra in range(1,6):
        for f in range(0,extra+1,2):
            for h in range(extra-f+1):
                c=extra-f-h;word=hword+'H'*h+'C'*c+'S'*f
                P,Q,R=(group(k,m,d) for k,m in zip('HCS',(h,c,f)))
                for u,us in P.items():
                    for v,vs in Q.items():
                        t=tuple(i-j-k for i,j,k in zip(goal,u,v))
                        for x,y,z in product(us,vs,R.get(t,())):yield word,initial+x+y+z
def own(word,q,d,kind):
    n=len(word);full=(1<<n)-1;current={};freq=defaultdict(int);hardw=hard(kind,3)[1]
    for m in range(1,full+1):
        if m.bit_count()==1:current[m]=word[m.bit_length()-1];continue
        if m.bit_count()>n-2 and m!=full:current[m]='';continue
        idx=[i for i in range(n) if m>>i&1];w=addv(*(q[i] for i in idx))
        allowed=[k for k,vs in weights(d).items() if w in vs]
        if m<16:
            ht=addv(*(hardw[i] for i in idx))
            allowed=[k for k in allowed if ht in weights(3)[k]]
        found=set()
        for p in parts(m):
            if len(p)<2:continue
            for z in product(*(current[h] for h in p)):
                if m==full:freq[key(z)]+=1
                else:found.update(k for k in allowed if parent(''.join(z)+k))
        current[m]=found
    return dict(freq)
def code(q):return sum((x+4)*10**i for i,x in enumerate(q+(0,)*(3-len(q))))
def compute(kind,d,verify=False,compiler_dir=WORK):
    st=perf_counter();src=WORK/'B19TorusTrees.cs';exe=compiler_dir/'B19TorusTrees.exe'
    if verify or not exe.is_file() or exe.stat().st_mtime<src.stat().st_mtime:
        csc=Path(os.environ['SystemRoot'])/'Microsoft.NET/Framework64/v4.0.30319/csc.exe'
        result=subprocess.run([str(csc),'/nologo','/optimize+','/out:'+str(exe),str(src)],cwd=WORK,
                    env=dict(os.environ,TEMP=str(compiler_dir),TMP=str(compiler_dir)),capture_output=True,text=True)
        if result.returncode:raise ValueError(result.stdout,result.stderr)
    rows=list(cases(kind,d));keys=list(json.loads((A/'A0021-price-pooled.json').read_bytes())['units'])
    pos={100*h+10*c+f:i for i,k in enumerate(keys) for h,c,f in [tuple(map(int,k.split(',')))]}
    p=np.zeros((len(rows),len(keys)),dtype=np.uint32);labels=np.zeros((len(rows),9,3),dtype=np.int8)
    outer=np.empty(len(rows),dtype=np.int16)
    inp=''.join(f"{word} {d} "+','.join(map(str,map(code,w)))+'\n' for word,w in rows)
    print('cases',kind,d,len(rows),'seconds',round(perf_counter()-st,2),flush=True)
    program=subprocess.Popen([str(exe)],stdin=subprocess.PIPE,stdout=subprocess.PIPE,cwd=WORK.parent,text=True)
    out,err=program.communicate(inp);assert program.returncode==0
    lines=out.splitlines();assert len(lines)==len(rows)
    checks=0
    for j,((word,w),line) in enumerate(zip(rows,lines)):
        for token in line.split():
            k,q=map(int,token.split('='));p[j,pos[k]]=q
        labels[j,:len(word),:d]=w
        k=key(word);outer[j]=keys.index(k);assert p[j,outer[j]]==1
        if len(word)<=5 or len(word)<=7 and j%137==0:
            assert {keys[i]:int(p[j,i]) for i in np.flatnonzero(p[j])}==own(word,w,d,kind);checks+=1
    fn=WORK/f'B19-torus-trees-{kind}-{d}.npz'
    if verify:
        with np.load(fn) as x:
            for name,z in [('counts',p),('labels',labels),('outer',outer)]:assert np.array_equal(z,x[name])
    else:np.savez_compressed(fn,counts=p,labels=labels,outer=outer)
    doc=dict(chart=kind,residual_tori=d,number_patterns=len(rows),independent_small_cases=checks,keys=keys,
             array_hashes={k:sha256(x.tobytes()).hexdigest() for k,x in [('counts',p),('labels',labels),('outer',outer)]},
             numbers_by_arity={n:sum(len(w)==n for w,q in rows) for n in range(5,10)},
             encoded_soft_weights='first normal, then each surviving independent tangent boost; twice all charges')
    publish(fn.stem+'.json',doc,verify);print('complete',kind,d,len(rows),round(perf_counter()-st,2),flush=True)

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('chart',choices=['form','metric','mixed']);ap.add_argument('tori',type=int,choices=[1,2,3]);ap.add_argument('--verify',action='store_true');v=ap.parse_args()
    with scratch('check-native-') if v.verify else nullcontext(WORK) as compiler_dir:
        compute(v.chart,v.tori,v.verify,compiler_dir)
