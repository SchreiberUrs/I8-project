"""All compatible transverse weights, with an independent small subset replay."""
from collections import Counter
from itertools import combinations_with_replacement,product
from pathlib import Path
from time import perf_counter
import json,os,subprocess
from A0019_primitive_price import key,regular_hist,unaltered,controls
from A0012_tree_transport import root,partitions
ROOT=Path(__file__).resolve().parent
W=((-4,-2,0,2,4),(-2,0,2),(-3,-1,1,3))
def inputs():
    for n in range(5,10):
        for h,c,s in regular_hist(n):
            if h<4:continue
            word='H'*h+'C'*c+'S'*s
            ranges=[list(combinations_with_replacement(q,k)) for q,k in zip(W,(h-4,c,s))]
            for z in product(*ranges):
                st=(4,4,-4,-4)+sum(z,())
                if sum(st)==-4:yield word,st
def independence(word,q):
    n=len(word);size=(1<<n)-1;current={};reads=Counter()
    for m in range(1,size+1):
        if m.bit_count()==1:current[m]=word[m.bit_length()-1];continue
        if m.bit_count()>n-2 and m!=size:current[m]='';continue
        options=set()
        for groups in partitions(m):
            if len(groups)<2:continue
            for ch in product(*(current[p] for p in groups)):
                if m==size:reads[tuple(ch.count(x) for x in 'HCS')]+=1
                else:
                    weight=sum(w for i,w in enumerate(q) if m>>i&1)
                    options.update(x for x,allow in zip('HCS',W) if weight in allow and root(ch+(x,)))
        current[m]=''.join(sorted(options))
    return reads
def main():
    controls();st=perf_counter();cases=list(inputs())
    inp=''.join(w+' '+','.join(map(str,q))+'\n' for w,q in cases);csc=Path(os.environ['SystemRoot'])/'Microsoft.NET/Framework64/v4.0.30319/csc.exe'
    env=dict(os.environ,TEMP=str(ROOT),TMP=str(ROOT));exe=ROOT/'A0020Weights.exe'
    subprocess.run([str(csc),'/nologo','/optimize+','/out:'+str(exe),'A0020Weights.cs'],cwd=ROOT,env=env,stdout=subprocess.PIPE,check=True)
    out=subprocess.run([str(exe)],cwd=ROOT.parent,env=env,input=inp,text=True,stdout=subprocess.PIPE,check=True).stdout.splitlines()
    assert len(out)==len(cases);rows=[];hist=Counter();tests=0
    for i,((w,q),line) in enumerate(zip(cases,out)):
        ww,ss,*values=line.split();assert ww==w and list(map(int,ss.split(',')))==list(q)
        z=tuple(w.count(i) for i in 'HCS');r={}
        for value in values:
            k,v=map(int,value.split(','));r[(k//100,k//10%10,k%10)]=v
        ref=unaltered(z,len(w)-2,False);assert all(v<=ref[k] for k,v in r.items()) and r[z]==1
        if all(x<=7 for x in [len(w)]) and i%7==0:
            assert r==independence(w,q);tests+=1
        hist[key(z)]+=1;rows.append([key(z),list(q),{key(k):v for k,v in sorted(r.items())}])
    print(json.dumps(dict(twice_charge=-4,number_patterns=len(rows),patterns_by_histogram=hist,
        independent_subset_replays=tests,rows=rows,seconds=perf_counter()-st),indent=2))
if __name__=='__main__':main()
