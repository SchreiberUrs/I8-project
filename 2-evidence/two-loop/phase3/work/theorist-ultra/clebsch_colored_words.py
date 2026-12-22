"""Cycle indices of the top two edge bins with repeated neutral colours and two distinct charged marks.
Physical theta, directed FP, grouped short bubble and species-blind denominator geometry.
No marked-graph identity or local-vertex transposition is assumed to act freely.
"""
from collections import Counter
from functools import cache
from fractions import Fraction as Q
from itertools import product
from math import factorial,prod,comb
from time import monotonic
import numpy as np, json,sys
from clebsch_measurement_forecast import load,TRACK,ROOT,pins
ID=(0,1,2);SW=(1,0,2);SWG=(0,2,1);CY=(1,2,0)
def ordinary(s):
    h,c,f=map(s.count,'HCS')
    return (not c and not f and h>=3 or c==2 and not f and h>=1 or (h,c,f)==(0,3,0) or
            not c and f==2 and h>=1 or c==1 and f==2 or not c and f==4)
def fp(a,b,s):
    h,c,f=map(s.count,'HCS')
    if a==b=='v':return h==1 and c==f==0
    if a!=b:return f==1 and not c
    return (h>=1 and c==f==0 or c==1 and not f or not c and f==2)
def content(mark,hards):
    return ''.join('C' if x=='N' else hards['AB'.index(x)] for x in mark)
@cache
def adjacency(fam,mark,hards):
    sp='vw' if fam=='F' else 'HCS' if fam=='P' else '1'
    s=content(mark,hards)
    return np.array([[int(ordinary(i+j+s) if fam=='P' else fp(i,j,s) if fam=='F' else True)
                     for j in sp] for i in sp],np.int64)
@cache
def paths(fam,marks,hards,pal):
    nv={'P':3,'F':2,'D':1}[fam]
    I=np.eye(nv,dtype=np.int64)
    if fam!='D':
        run=0;cap=4 if fam=='P' else 2
        for w in marks:
            run=run+len(w) if w and all(c=='N' for c in w) else 0
            if run>cap:return np.zeros_like(I)
    if pal:
        assert marks==marks[::-1]
        mid=len(marks)//2;M=I
        for m in marks[:mid]:M=M@adjacency(fam,m,hards)
        allowed=np.diag(adjacency(fam,marks[mid],hards)) if len(marks)%2 else np.ones(nv,np.int64)
        return np.diag(M@allowed)
    M=I
    for m in marks:M=M@adjacency(fam,m,hards)
    return M
def orbit(perm):
    left=set(range(len(perm)));bags=[]
    while left:
        j=min(left);a=[]
        while j in left:left.remove(j);a.append(j);j=perm[j]
        bags.append(tuple(a))
    return bags
@cache
def ends(fam,perm,rev,e0,e1,hards):
    # Retain the endpoint choices for one representative of each path cycle.
    if fam=='G':return (np.array([[1,1]],np.int64),)
    sp=['HCS']*3 if fam=='P' else ['HCS','vw','vw'] if fam=='F' else ['1']*3
    bags=orbit(perm);poss=[list(product(range(len(sp[b[0]])),repeat=2)) for b in bags]
    ret=[[] for b in bags];m0=content(e0,hards);m1=content(e1,hards)
    def vertex(S,M):
        return bool(ordinary(''.join(S)+M)) if fam=='P' else bool(fp(S[1],S[2],S[0]+M)) if fam=='F' else True
    for c in product(*poss):
        l=[None]*3;r=[None]*3
        for b,(a,d) in zip(bags,c):
            for j,i in enumerate(b):
                alpha,beta=(d,a) if j%2 and rev else (a,d)
                l[i],r[i]=sp[i][alpha],sp[i][beta]
        if fam=='F':r[1],r[2]=r[2],r[1]
        if vertex(l,m0) and vertex(r,m1):
            for bag,idx in zip(ret,c):bag.append(idx)
    return tuple(np.array(z,np.int64).reshape((-1,2)) for z in ret)
@cache
def species(fam,perm,rev,marks,e0,e1,hards):
    bags=orbit(perm);idx=ends(fam,perm,rev,e0,e1,hards)
    if not len(idx[0]):return 0
    values=1
    for b,sub in zip(bags,idx):
        j=b[0];kind='P' if fam in ('P','G') or (fam=='F' and j==0) else 'F' if fam=='F' else 'D'
        M=paths(kind,marks[j],hards,rev and len(b)%2==1)
        values=values*M[sub[:,0],sub[:,1]]
    return int(np.sum(values))
def group(fam):
    if fam=='G':return [((0,),False,1),((0,),True,1)],2
    if fam=='F':return [(ID,False,1),(SWG,True,1)],2
    return [(p,r,m) for p,m in ((ID,1),(SW,3),(CY,2)) for r in (False,True)],12
def inventory(n,hards,penultimate,fam):
    e=n+2;k=e-int(penultimate);group_terms,order=group(fam);out=Counter()
    for perm,rev,number in group_terms:
        legs=len(perm)
        lens=[(k,)] if legs==1 else ((i,j,k-i-j) for i in range(k+1) for j in range(k-i+1))
        for ll in lens:
            if any(ll[i]!=ll[v] for i,v in enumerate(perm)):continue
            path=[];p=2;act=[1,0] if rev else [0,1]
            for z in ll:path.append(tuple(range(p,p+z)));p+=z
            for i,ps in enumerate(path):act.extend(path[perm[i]][::-1] if rev else path[perm[i]])
            fixed=[i for i,j in enumerate(act) if i==j];initial=[0,0]+[1]*k
            extras=[None] if not penultimate else [j for j in fixed if j>=2 or fam!='G']
            for extra in extras:
                cap=initial.copy()
                if extra is not None:cap[extra]+=1
                places=[v for v in fixed if cap[v]]
                for A,B in product(places,repeat=2):
                    if A==B and cap[A]!=2:continue
                    neutral=cap.copy();neutral[A]-=1;neutral[B]-=1
                    marks=['N'*q+('A' if j==A else '')+('B' if j==B else '') for j,q in enumerate(neutral)]
                    path_marks=tuple(tuple(marks[j] for j in inds) for inds in path)
                    ways=species(fam,perm,rev,path_marks,marks[0],marks[1],hards)
                    if not ways:continue
                    seen=set();cycles=[]
                    for i,count in enumerate(neutral):
                        if not count or i in seen or count==2:continue
                        j=i;length=0
                        while j not in seen:
                            seen.add(j);length+=1;j=act[j]
                        assert j==i;cycles.append(length)
                    cm=24*number//order
                    if 2 in neutral:
                        assert neutral.count(2)==1
                        for part in ((1,1),(2,)):
                            out[tuple(sorted((*cycles,*part)))]+=cm*ways//2
                    else:out[tuple(sorted(cycles))]+=cm*ways
    assert all(sum(key)==n for key in out)
    return out
@cache
def colours(cycles,counts):
    if not cycles:return int(not any(counts))
    l=cycles[-1];s=0
    for i,c in enumerate(counts):
        if c<l:continue
        z=list(counts);z[i]-=l
        s+=colours(cycles[:-1],tuple(sorted((q for q in z if q),reverse=True)))
    return s
def word_count(index,counts):
    n=sum(v*colours(k,counts) for k,v in index.items())
    assert n%24==0 and n>=0
    return n//24
def raw(n,hh,pen):
    hard='C'*(2-hh)+'H'*hh
    P,F,G,D=[inventory(n,hard,pen,fam) for fam in ('P','F','G','D')]
    for k,v in G.items():P[k]-=3*v;F[k]-=v
    return [P,F,G,D]
def archived():
    detail=load(TRACK,'A0021-ranktwo-flow.json')['raw_upper_detail'];dic={}
    for item,r in detail.items():
        h,a,b,x,y=item.split(',');n=8-int(a)-int(b);hh=(x=='H')+(y=='H')
        for E,p,f,g,cap in r['bins']:
            pen=n+5-E;assert pen in (0,1)
            tag=(n,hh,pen)
            if tag in dic:assert dic[tag]==(p,f,g,cap)
            dic[tag]=(p,f,g,cap)
    return dic
def encode(c):return {','.join(map(str,k)):v for k,v in c.items() if v}
def run(nmin=2,save=False):
    st=monotonic();d=archived();ans={}
    for tag in sorted(d,reverse=True):
        n,hh,pen=tag
        if n<nmin:continue
        r=raw(n,hh,pen);first=[word_count(t,(1,)*n) for t in r];last=min(first[0]+first[1],first[3])
        assert tuple(first[:3]+[last])==d[tag],(tag,first,d[tag])
        ans[','.join(map(str,tag))]=[encode(v) for v in r]
        print('exact cycle indices',tag,'labelled control',first[:3],round(monotonic()-st,1),flush=True)
        species.cache_clear()
    result=dict(inputs=pins,common_cycle_index_denominator=24,types=['physical','directed_FP','grouped_CC','species_blind_geometry'],indices=ans)
    if save:(ROOT/'clebsch-colored-word-index.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
if __name__=='__main__':run(next((int(z) for z in sys.argv[1:] if not z.startswith('--')),2),'--save' in sys.argv)

