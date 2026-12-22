"""Resolve both additional tangent Cartans on four-plane products and their complete stationary trees."""
from collections import Counter
from itertools import combinations,combinations_with_replacement,product
from pathlib import Path
from subprocess import run
from time import perf_counter
import json,sys
from A0019_primitive_price import key,load
from A0012_tree_transport import root,partitions
from A0020_weighted_trees import W
from A0013_angular_transfer import controls
import numpy as np
WORK=Path(__file__).resolve().parent
def weights():
    V=[tuple(v*int(i==j) for j in range(3)) for i in range(3) for v in (-2,2)]+[(0,0,0)]*5
    add=lambda xs:tuple(map(sum,zip(*xs)))
    H={add(v) for v in combinations_with_replacement(V,2)};C={add(v) for v in combinations(V,3)}
    S={add((x,y)) for x in V for y in product((-1,1),repeat=3)}
    allw=dict(H=H,C=C,S=S)
    for (s,z),w,bound in zip(allw.items(),W,(4,6,5)):assert z=={v for v in product(w,repeat=3) if sum(map(abs,v))<=bound}
    return allw
def secondary(word,w,kind,ws):
    if kind=='four':fixed={i:(0,0) for i in range(4)}
    else:
        h=word.count('H');fixed={0:(0,0),1:(0,0),h:(2,2),h+1:(-2,-2)}
    assert all((w[i],*v) in ws[word[i]] for i,v in fixed.items())
    groups={}
    for i,(s,q) in enumerate(zip(word,w)):
        if i not in fixed:groups.setdefault((s,q),[]).append(i)
    choices=[combinations_with_replacement(sorted((b,c) for a,b,c in ws[s] if a==q),len(ix)) for (s,q),ix in groups.items()]
    for c in product(*choices):
        swapped=tuple(tuple(sorted((v,u) for u,v in m)) for m in c)
        if c>swapped:continue
        out=dict(fixed)
        for ix,vals in zip(groups.values(),c):out.update(zip(ix,vals))
        v=tuple(out[i] for i in range(len(w)))
        a,b=zip(*v)
        if not sum(a) and not sum(b):yield a,b
def independent(word,w,z,ws):
    full=2**len(w)-1;F={};out=Counter()
    for a in range(1,full+1):
        if a.bit_count()==1:F[a]=word[a.bit_length()-1];continue
        F[a]=''
        if a.bit_count()==len(w)-1:continue
        q=tuple(sum(v[i] for i in range(len(w)) if a>>i&1) for v in (w,*z))
        allowed={s for s in 'HCS' if q in ws[s]}
        for blocks in partitions(a):
            if len(blocks)<2:continue
            for children in product(*(F[b] for b in blocks)):
                if a==full:out[key(tuple(children.count(s) for s in 'HCS'))]+=1
                else:F[a]=''.join(sorted(set(F[a])|{s for s in allowed if root(children+(s,))}))
    return dict(out)
def main():
    controls();st=perf_counter();ws=weights();cases=[];labels=[];original={}
    for kind,source in [('four','A0020-weighted-trees'),('mixed','A0021-mixed-trees')]:
        for i,(k,w,y) in enumerate(load(source)['rows']):
            if 'bosons' in sys.argv:
                if kind!='mixed' or k!='2,7,0':continue
            elif len(w)!=9 or int(k.split(',')[2])!=4:continue
            word=''.join(s*n for s,n in zip('HCS',map(int,k.split(','))));label=(kind,i);original[label]=y
            for v in secondary(word,tuple(w),kind,ws):cases.append((word,w,v));labels.append(label)
    inp=''.join(w+' '+','.join(map(str,a))+' '+','.join(map(str,b))+' '+','.join(map(str,c))+'\n' for w,a,(b,c) in cases)
    p=run([str(WORK/'A0021WeylTrees.exe')],cwd=WORK.parent,input=inp,text=True,capture_output=True,check=True)
    groups={k:{} for k in original};checks=0
    for i,(case,label,line) in enumerate(zip(cases,labels,p.stdout.splitlines(),strict=True)):
        word,w,t=case;ww,aa,bb,cc,*values=line.split();assert ww==word and w==list(map(int,aa.split(','))) and t==tuple(tuple(map(int,v.split(','))) for v in (bb,cc))
        nums={}
        for v in values:
            k,m=map(int,v.split(','));nums[key((k//100,k//10%10,k%10))]=m
        assert all(v<=original[label][k] for k,v in nums.items());assert nums[key(tuple(word.count(s) for s in 'HCS'))]==1
        z=tuple(sorted(nums.items()));groups[label].setdefault(z,t)
        if i%max(1,len(cases)//5)==0:
            controls();assert nums==independent(word,w,t,ws);checks+=1
    out={k:[] for k in ('four','mixed')};cnt=0;unique=0
    for label,g in groups.items():
        assert g
        names=sorted(original[label]);ls=list(g);M=np.array([[dict(x).get(k,0) for k in names] for x in ls],np.int64)
        keep=[j for j,q in enumerate(M) if not np.any(np.all(M>=q,axis=1)&np.any(M>q,axis=1))]
        out[label[0]].append([label[1],[[list(g[ls[j]]),dict(ls[j])] for j in keep]])
        cnt+=len(keep);unique+=len(g)
    print(json.dumps(dict(allowed_pairs={s:sorted(z) for s,z in ws.items()},all_extra_weight_configurations=len(cases),
        first_weight_rows=len(original),distinct_tree_vectors=unique,componentwise_maximal_tree_vectors=cnt,
        literal_subset_replays=checks,rank_four_frontiers=out,seconds=perf_counter()-st),indent=2))
if __name__=='__main__':controls();main()

