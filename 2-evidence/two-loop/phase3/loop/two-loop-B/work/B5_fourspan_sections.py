"""Polarized five-plane Gram/flag tensors evaluated on four-plane extremal GL3 flags."""
from itertools import combinations,permutations,product
from functools import cache
from collections import Counter
from math import prod
from pathlib import Path
import json,random,sys
import numpy as np
from B5_sixplane_11_sizes import ARCH
sys.path.insert(0,str(ARCH))
from seven_corner_terminal_rank import group
from geometric_trace_map import rr,det
from seven_fourplane_flags import balanced
P=1009
root=Path(__file__).resolve().parent
def sgn(seq):return 1-2*(sum(x>y for j,x in enumerate(seq) for y in seq[j+1:])%2)
sets={k:list(combinations(range(7),k)) for k in range(2,6)}
index={c:(k,j) for k,items in sets.items() for j,c in enumerate(items)}
@cache
def orbit(c):
    k,j=index[c];T=group[:,c];s=np.ones(len(group),dtype=np.int16)
    for a,b in combinations(range(k),2):s*=np.where(T[:,a]>T[:,b],-1,1).astype(np.int16)
    masks=(1<<T).sum(axis=1);table=np.zeros(128,dtype=np.int16)
    for j,sub in enumerate(sets[k]):table[sum(1<<a for a in sub)]=j
    return s,table[masks]
def frame(seed):
    rng=np.random.default_rng(seed)
    while True:
        z=rng.integers(0,P,(7,7));r,c,_=rr(np.column_stack((z,np.eye(7,dtype=np.int64))),P)
        if c[:7]==list(range(7)):break
    zz=r[:,7:].T[::-1].copy()
    assert np.array_equal(zz[::-1]@z.T%P,np.eye(7,dtype=np.int64))
    return [np.array([det(x[:len(c),c],P) for k in sets for c in sets[k]],dtype=np.int16) for x in (z,zz)]
def fixture(n):
    vals=np.array([frame(62241+i) for i in range(n)]).transpose(1,2,0).copy()
    tables={}
    ix=0
    for k,U in sets.items():
        for u in U:
            s,perm=orbit(u)
            for side in (0,1):tables[side,u]=(vals[side,ix+perm].astype(np.int32)*s[:,None]%P).astype(np.int16)
        ix+=len(U)
    return tables
def candidate(nu,eps,rng):
    counts=[tuple(2+sum(eps[i]==s for i,h in enumerate(nu) if h>j) for s in (1,-1)) for j in range(nu[0])]
    budget=6-nu[0]
    # A regular Sp4 two-form consumes two physical spinor slots, a mass four.
    maxm=budget-abs(sum(l-r for l,r in counts))//4
    mass=rng.randint(max(0,maxm-2),maxm)
    ed=[rng.choice(sets[2]) for _ in range(mass)]
    nc=budget-mass
    bare=rng.randrange(max(0,nc-abs(sum(l-r for l,r in counts))//4)+1)
    counts+= [(2,2)]*bare
    pair_count=2*(nc-bare)
    nodes=[];open_slots=[]
    for ci,(l,r) in enumerate(counts):
        nclose=min(l,r)
        if rng.random()<.48:nclose=max(0,nclose-1)
        labels=rng.sample(range(7),nclose)
        nodes.append([l,r,labels,[]]);open_slots += [ci]*(l+r-2*nclose)
    for j in range(pair_count):
        open_slots +=[len(nodes)]*2;nodes.append([0,0,[],[]])
    if len(open_slots)>20:return None
    for _ in range(16):
        rng.shuffle(open_slots)
        edges=list(zip(open_slots[::2],open_slots[1::2]))
        if all(a!=b for a,b in edges):break
    else:return None
    for i,(a,b) in enumerate(edges):
        choices=list(set(range(7))-set(nodes[a][2])-set(nodes[b][2]))
        if not choices:return None
        label=rng.choice(choices)
        nodes[a][3].append((i,0,label));nodes[b][3].append((i,1,label))
    return nodes,len(edges),ed
def terms(cand):
    nodes,num,ed=cand
    # Join per-vertex orientation assignments with early propagation.
    constraints=[]
    for l,r,closed,slots in nodes:
        choices=[]
        for bits in product((0,1),repeat=len(slots)):
            if l and sum(v==0 for v in bits)!=l-len(closed):continue
            if not l and len(set(bits))!=1:continue
            labels=[list(closed),list(closed)]
            colours=[x for _ in closed for x in (0,1)]+list(bits)
            sign=sgn(colours)
            mask=val=0
            for bit,(i,end,leg) in zip(bits,slots):
                mask|=1<<i;val|=(bit^end)<<i
                labels[bit].append(leg)
            if any(len(set(z))!=len(z) for z in labels):continue
            for z in labels:sign*=sgn(z)
            factors=tuple((h,tuple(sorted(z))) for h,z in enumerate(labels) if z)
            choices.append((mask,val,sign,factors))
        if not choices:return {}
        constraints.append(choices)
    constraints.sort(key=len)
    z=Counter()
    def visit(j,known,ans,sign,word):
        if j==len(constraints):
            z[tuple(sorted(word))]+=sign*(-1)**ans.bit_count();return
        for mask,val,s,fs in constraints[j]:
            if (ans^val)&mask&known:continue
            visit(j+1,known|mask,ans|val,s*sign,word+fs)
    visit(0,0,0,1,())
    return {k:v for k,v in z.items() if v}
def evaluate(z,ed,table):
    v=0
    for word,c in z.items():
        w=table[word[0]].astype(np.int32)
        for key in word[1:]:w=w*table[key]%P
        v=(v+c*w)%P
    if not z:return None
    for e in ed:
        for k in (0,1):v=v*table[k,tuple(e)]%P
    return v.sum(axis=0)%P
def run(nu,eps,lim=600,verify=False):
    sig=tuple(sorted((x*s for x,s in zip(nu,eps)),reverse=True));mu=tuple(4+x for x in sig)
    a=(sum(mu)-4)//4;assert sum(mu)%4==0
    shape=(12,12,*(a+x for x in mu));cap=balanced(7,a+4,shape,a%2)
    sizes=json.loads((ARCH/'seven-gram-leading-exact.json').read_bytes())['labels']
    maxrank=min(cap,next(v['dimension'] for v in sizes if tuple(v['shape'])==nu))
    name='B5-4D-'+''.join(map(str,nu))+'-'+''.join('p' if x==1 else 'm' for x in eps)
    path=root/(name+'.json')
    receipt=json.loads(path.read_bytes()) if path.exists() else dict(nu=nu,eps=eps,cap=maxrank,columns=[],tried=0)
    if not verify and len(receipt['columns'])==maxrank:return
    print(name,'target',maxrank,'flag dimension',cap,flush=True)
    table=fixture(maxrank+3);piv={}
    def add(v):
        for k,row in piv.items():
            if v[k]:v=(v-int(v[k])*row)%P
        nz=np.flatnonzero(v)
        if not len(nz):return None
        k=int(nz[0]);d=int(v[k]);piv[k]=v*pow(d,-1,P)%P
        return [k,d]
    for col in receipt['columns']:
        cand=col['tensor'];assert add(evaluate(terms(cand),cand[2],table))==col['pivot']
    if verify:return len(piv)
    rng=random.Random(232358+sum(nu))
    for i in range(lim):
        cand=candidate(nu,eps,rng)
        if i<receipt['tried']:continue
        if cand:
            z=terms(cand)
            if z and len(z)<=10:
                v=evaluate(z,cand[2],table);res=add(v)
                if res:receipt['columns'].append(dict(tensor=cand,pivot=res))
        if i%125==0 or i+1==lim or len(piv)==maxrank:
            receipt['tried']=i+1;path.write_text(json.dumps(receipt,separators=(',',':')))
            print(name,i,len(piv),flush=True)
        if len(piv)==maxrank:break
    return len(piv)
if __name__=='__main__':
    for spec in sys.argv[1:]:
        nu,eps,limit=spec.split(':')
        run(tuple(map(int,nu)),tuple(1 if e=='p' else -1 for e in eps),int(limit))
