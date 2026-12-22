"""Tree-dressed stationary products on four identical-pair form backgrounds."""
from collections import Counter
from contextlib import nullcontext
from B19_scratch import scratch
from functools import cache
from itertools import combinations_with_replacement, product
from pathlib import Path
import argparse
import os
import subprocess
from B18_flags import WORK, publish

A=WORK.parents[1]/'two-loop-A/work'
WEIGHTS={'H':(-4,-2,0,2,4),'C':(-2,0,2),'S':(-3,-1,1,3)}
FIXED=(2,2,-2,-2)
def cases():
    for n in range(5,10):
        e=n-4
        for f in range(0,e+1,2):
            for h in range(e-f+1):
                c=e-f-h
                word='CCCC'+'H'*h+'C'*c+'S'*f
                ranges=[combinations_with_replacement(WEIGHTS[k],m) for k,m in zip('HCS',(h,c,f))]
                for z in product(*ranges):
                    w=FIXED+sum(z,())
                    if sum(w)==-4:yield word,w

@cache
def parts(s):
    if not s:return [()]
    x=s&-s
    return [(b,)+t for b in range(x,s+1) if b&s==b and b&x for t in parts(s^b)]

def parent(s):
    h,c,f=(s.count(i) for i in 'HCS')
    return (c==f==0 and h>=3 or c==2 and f==0 and h>=1 or c==3 and f==h==0
            or c==0 and f==2 and h>=1 or c==1 and f==2 or c==0 and f==4)

def key(word):return ','.join(str(word.count(i)) for i in 'HCS')

def reference(word,weights):
    full=(1<<len(word))-1
    currents={}
    for b in range(1,full):
        i=b.bit_length()-1
        if b==1<<i:currents[b]=word[i];continue
        options=set()
        if b.bit_count()<=len(word)-2:
            w=sum(v for i,v in enumerate(weights) if b>>i&1)
            for p in parts(b):
                if len(p)<2:continue
                for ch in product(*(currents[k] for k in p)):
                    for k,ws in WEIGHTS.items():
                        if b<16 and (abs(w)>2 or k=='H' and 3*abs(w)>4):continue
                        if w in ws and parent(''.join(ch)+k):options.add(k)
        currents[b]=options
    out=Counter()
    for p in parts(full):
        if len(p)>=2:
            for v in product(*(currents[k] for k in p)):out[key(v)]+=1
    return dict(out)


def compute(verify=False,compiler_dir=WORK):
    source=(A/'A0020Weights.cs').read_text()
    mark='if(only==0)continue;'
    replacement='''// The three mutually orthogonal hard boosts give (w,w,w).
                // Pure hard same-sign pairs have no current. Three-hard nonzero weight permits C only.
                if(b<16){if(Math.Abs(mass[b])>2)only=0;else if(3*Math.Abs(mass[b])>4)only&=~1;}
                '''+mark
    assert source.count(mark)==1
    # Numeric histogram keys: counts never exceed nine here.
    src=WORK/'B19FormTrees.cs';data=source.replace(mark,replacement)
    if not src.exists() or src.read_text()!=data:src.write_text(data,encoding='utf-8')
    exe=compiler_dir/'B19FormTrees.exe'
    if verify or not exe.exists() or exe.stat().st_mtime<src.stat().st_mtime:
        csc=Path(os.environ['SystemRoot'])/'Microsoft.NET/Framework64/v4.0.30319/csc.exe'
        subprocess.run([str(csc),'/nologo','/optimize+','/out:'+str(exe),str(src)],cwd=WORK,
                       env=dict(os.environ,TEMP=str(compiler_dir),TMP=str(compiler_dir)),stdout=subprocess.PIPE,check=True)
    allrows=list(cases());inp=''.join(u+' '+','.join(map(str,w))+'\n' for u,w in allrows)
    raw=subprocess.run([str(exe)],input=inp,cwd=WORK.parent,text=True,stdout=subprocess.PIPE,check=True).stdout.splitlines()
    checks=0;rows=[];hist=Counter()
    assert len(raw)==len(allrows)
    for i,((word,w),s) in enumerate(zip(allrows,raw)):
        lab,charge,*nums=s.split();assert lab==word and list(map(int,charge.split(',')))==list(w)
        v={}
        for nm in nums:
            k,n=map(int,nm.split(','));v[f'{k//100},{k//10%10},{k%10}']=n
        assert v[key(word)]==1
        if len(word)<=6 or len(word)==7 and i%9==0:
            assert v==reference(word,w);checks+=1
        hist[key(word)]+=1;rows.append([key(word),list(w),v])
    return dict(rows=rows,patterns_by_histogram=dict(hist),independent_small_checks=checks,
                order='four hard forms first, then H,C,S',doubled_total=-4)

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--verify',action='store_true');args=ap.parse_args()
    with scratch('check-native-') if args.verify else nullcontext(WORK) as compiler_dir:
        r=compute(args.verify,compiler_dir)
    publish('B19-form-trees.json',r,args.verify);print(len(r['rows']),r['independent_small_checks'])
