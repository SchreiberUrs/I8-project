"""Complete stationary insertions of the certified two-graviton two-three-form hard quartet."""
from collections import Counter
from itertools import combinations_with_replacement,product
from pathlib import Path
from subprocess import run
from time import perf_counter
import json
from A0020_weighted_trees import W,independence
from A0019_primitive_price import unaltered,regular_hist,key,controls,load
WORK=Path(__file__).resolve().parent
def main():
    controls();st=perf_counter();w=load('A0021-mixed-vacua')['recipes']['two_metric_two_form']['witness'];assert w and int(w[1])
    cases=[]
    for n in range(5,10):
        for h,c,s in regular_hist(n):
            if min(h,c)<2:continue
            word='H'*h+'C'*c+'S'*s
            rg=[combinations_with_replacement(v,k) for v,k in zip(W,(h-2,c-2,s))]
            for H,C,S in product(*rg):
                q=(4,-4)+H+(2,-2)+C+S
                if sum(q)==-4:cases.append((word,q))
    text=''.join(a+' '+','.join(map(str,q))+'\n' for a,q in cases)
    child=run([str(WORK/'A0020Weights.exe')],cwd=WORK.parent,input=text,text=True,capture_output=True,check=True)
    rows=[];tests=0;hist=Counter()
    for i,((word,q),line) in enumerate(zip(cases,child.stdout.splitlines(),strict=True)):
        ww,ss,*vs=line.split();assert ww==word and tuple(map(int,ss.split(',')))==q
        h=tuple(word.count(s) for s in 'HCS');z={}
        for v in vs:
            k,num=map(int,v.split(','));z[k//100,k//10%10,k%10]=num
        assert z[h]==1 and all(k in unaltered(h,len(word)-2,False) and a<=unaltered(h,len(word)-2,False)[k] for k,a in z.items())
        if len(word)<=7 and i%7==0:assert z==independence(word,q);tests+=1
        rows.append([key(h),list(q),{key(a):v for a,v in sorted(z.items())}]);hist[key(h)]+=1
    print(json.dumps(dict(number_patterns=len(rows),patterns_by_histogram=hist,independent_small_checks=tests,
        certified_hard_waves=w,rows=rows,seconds=perf_counter()-st),indent=2))
if __name__=='__main__':main()

