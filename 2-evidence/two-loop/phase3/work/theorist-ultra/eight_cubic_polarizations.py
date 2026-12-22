"""Chiral highest tensors at eight particles and the three ordinary highest-velocity primitive equations."""
from eight_cubic_label_word import *
from cubic_primitive_blocks import root
from time import monotonic
from itertools import product
from collections import Counter,defaultdict
from functools import cache
from flint import nmod_mat
import numpy as np
@cache
def swaps(m,source,dest):
    q=source^dest;between=((1<<max(source,dest))-(1<<min(source,dest)+1))
    if not (m>>source&1) or m>>dest&1:return None
    return m^(1<<source)^(1<<dest),(-1)**((m&between).bit_count())
@cache
def shrink(m,i,j):
    if not (m>>i&1 and m>>j&1):return None
    return m^(1<<i)^(1<<j),(-1)**(((m% (1<<j)).bit_count())+((m% (1<<i)).bit_count())-(j<i))
def label(m,i,j):
    for k in range(8):
        a=8*i+k;b=8*j+k
        if (m>>a&1) and not (m>>b&1):
            r=swaps(m,a,b);yield r
def angular(m,ops):
    for g,es in enumerate(ops):
        for i,j,z in es:
            for site in range(4):
                a=site*8+i;b=site*8+j
                if m>>a&1 and not m>>b&1:
                    t,c=swaps(m,a,b);yield (g,t),z*c
def beta(m,words):
    p={((),m):1};out=Counter()
    def act(w):
        if not w:return [(m,1)]
        z=Counter()
        for t,v in act(w[:-1]):
            for r,c in label(t,w[-1],w[-1]+1):z[r]+=v*c
        return [(k,v) for k,v in z.items() if v]
    for w,c in words:
        for k,v in act(w):out[k]+=c*v
    return [(k,v) for k,v in out.items() if v]
def scenarios(tag,ell):
    if tag=='absolute':
        ops=[[(4*a+2,4*a,1) for a in range(2)]+[(4*a+1,4*a+3,-1) for a in range(2)],[(4*a+3,4*a+2,1) for a in range(2)]]
        ww=[[(1,3,1)],[(1,2,1)],[(0,1,1),(2,3,-1)]]
        forms=[[(u,v,c) for a,b,z in ww0 for u,v,c in ((a,b+4,z),(b,a+4,-z),(b+4,a,-z),(a+4,b,z))] for ww0 in ww]
        return (0,2,0),ops,forms
    ops=[[(4+b,b,1) for b in range(4)],[(4*a+1,4*a,1) for a in (0,1)],[(4*a+3,4*a+2,1) for a in (0,1)]]
    forms=[[(u,v,c) for u,v,c in ((b,d+4,1),(d,b+4,1),(d+4,b,-1),(b+4,d,-1))] for b,d in ((1,3),(1,2),(0,3))]
    return (2*ell,1,1),ops,forms
def reduce_rows(rows,N,P):
    piv={}
    for V in sorted(rows,key=len):
        while V:
            j=min(V);r=V[j];W=piv.get(j)
            if W is None:
                c=pow(r,-1,P);piv[j]={k:v*c%P for k,v in V.items()};break
            for k,t in W.items():
                u=(V.get(k,0)-r*t)%P
                if u:V[k]=u
                elif k in V:del V[k]
        if len(piv)==N:break
    return N-len(piv)
def calc(tag,ell,P,stride):
    tm=monotonic();wt,ops,forms=scenarios(tag,ell);src=ROOT/'eight-cubic-label-word.json';words=[(tuple(w),a*(10//b)) for w,a,b in json.loads(src.read_bytes())['words']]
    masks=[[m for m in range(256) if m.bit_count()==v] for v in (6,4,2,2)];g=defaultdict(list)
    pack=lambda m:sum(((m>>j)&1)<<(j*3) for j in range(8))
    pa=[pack(m) for m in range(256)];target=defaultdict(list);wc=[root(m) for m in range(256)]
    for c in masks[2]:
        for d in masks[3]:target[tuple(x+y for x,y in zip(wc[c],wc[d]))].append((c+(d<<8),pa[c]+pa[d]))
    for a in masks[0]:
        for b in masks[1]:
            k=tuple(t-v-z for t,v,z in zip(wt,wc[a],wc[b]))
            for m,h in target[k]:g[pa[a]+pa[b]+h].append(a+(b<<8)+(m<<16))
    size=sum(map(len,g.values()));print(tag,ell,'raw',size,'flavours',len(g),flush=True)
    rows=defaultdict(dict);wrows=defaultdict(dict);N=0;control=0
    for no,(weight,states) in enumerate(g.items()):
        cs=len(states);eq=defaultdict(dict)
        for i,m in enumerate(states):
            for j in range(1,4):
                for r,c in label(m,j,j-1):eq[j,r][i]=c
        if eq:
            T=np.zeros((len(eq),cs),np.int64)
            for j,v in enumerate(eq.values()):
                for i,c in v.items():T[j,i]=c
            N0,k=nmod_mat(T.tolist(),P).nullspace()
            if not k:continue
            K=np.array(N0.tolist(),np.int64)[:,:k]
        else:k=cs;K=np.eye(k,dtype=np.int64)
        def store_local(qq,global0):
            if not qq:return
            T=np.zeros((len(qq),cs),np.int64)
            for j,v in enumerate(qq.values()):
                for i,c in v.items():T[j,i]=c
            Z=T@K%P
            for (key,V) in zip(qq,Z):
                ids=np.flatnonzero(V)
                if len(ids):
                    d=global0[key];d.update((N+int(i),int(V[i])) for i in ids)
        A=defaultdict(Counter);B=defaultdict(Counter)
        for i,m in enumerate(states):
            for key,c in angular(m,ops):A[key][i]+=c
            for z,f in beta(m,words):
                for a,b in ((0,3),(1,2)):
                    for j,F0 in enumerate(forms):
                        for u,v,c in F0:
                            t=8*a+u;p=8*b+v
                            if not (z>>t&1 and z>>p&1):continue
                            o,sg=shrink(z,t,p)
                            if ((o*2654435761)&0xffffffff)%stride==0:B[j,o][i]+=f*c*sg
        store_local(A,rows);store_local(B,wrows);N+=k
        if no%25==0:swaps.cache_clear();shrink.cache_clear()
    swaps.cache_clear();shrink.cache_clear()
    print(tag,ell,'Schur',N,'angular equations',len(rows),'Ward equations',len(wrows),'built',round(monotonic()-tm,2),flush=True)
    base=reduce_rows([x.copy() for x in rows.values()],N,P)
    post=reduce_rows(list(rows.values())+list(wrows.values()),N,P)
    print(tag,ell,base,post,'end',round(monotonic()-tm,2),flush=True)
    return dict(tag=tag,spin=ell,source_weight=size,highest_label_weight=N,angle_rows=len(rows),ward_rows=len(wrows),connected=base,upper=post)
def run(save,tag,ell,P,stride):
    r=calc(tag,ell,P,stride);z=dict(prime=P,stride=stride,input_sha256={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),ROOT/'eight-cubic-label-word.json',ROOT/'cubic_primitive_blocks.py')},result=r)
    if save:(ROOT/f'eight-cubic-{tag}-{ell}-{P}-{stride}.json').write_text(json.dumps(z,separators=(',',':'))+'\n',encoding='ascii')
if __name__=='__main__':run('--save' in sys.argv,sys.argv[1],int(sys.argv[2]),int(sys.argv[3]),int(sys.argv[4]))
