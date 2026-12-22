"""Independent-flag ranks for genuine six-plane homogeneous chiral contacts on the five-span."""
from itertools import product,combinations
from functools import cache
from pathlib import Path
import random,json,sys
import numpy as np
from B5_sixplane_11_sizes import ARCH
sys.path.insert(0,str(ARCH))
from seven_gram_two_triples import fixture,ker,K,P
from seven_gram_crossed_cartan import pm,exterior_row
from seven_gram_symmetric_cartan import perm_indices
from seven_corner_terminal_rank import emap
root=Path(__file__).resolve().parent
def sg(v):return (-1)**sum(x>y for i,x in enumerate(v) for y in v[i+1:])
def flags(seed):
    sample=fixture(seed,True)
    if sample is None:return None
    masses,_,l,_=sample;J=np.kron(np.eye(7,dtype=np.int64),K.J2)
    mats=[]
    for c in (555893,834782):
        rng=np.random.default_rng(seed+c);z=l
        for i in range(3):
            b=ker(z@J);z=np.vstack((z,rng.integers(0,P,len(b))@b%P))
        assert len(ker(z))==7 and not np.any(z@J@z.T%P)
        mats.append({h:exterior_row(z[:h]) for h in range(4,8)})
    return masses,mats
def graph(heights,s,rng):
    sizes=heights+[4]*s;nodes=[];loose=[]
    for i,h in enumerate(sizes):
        full=h//2-int(rng.random()<.38)
        closed=rng.sample(range(7),full)
        nodes.append([closed,[]]);loose.extend([i]*(h-2*full))
    if len(loose)>12:return None
    for _ in range(22):
        rng.shuffle(loose)
        edges=list(zip(loose[::2],loose[1::2]))
        if all(a!=b for a,b in edges):break
    else:return None
    for j,(a,b) in enumerate(edges):
        free=set(range(7))-set(nodes[a][0])-set(nodes[b][0])
        if not free:return None
        k=rng.choice(sorted(free))
        nodes[a][1].append((j,0,k));nodes[b][1].append((j,1,k))
    return nodes,len(edges)
@cache
def index(seq):
    c=2*pm[:,[i//2 for i in seq]]+np.array([i%2 for i in seq]);s=np.ones(len(pm),dtype=np.int16)
    for i,j in combinations(range(len(seq)),2):s*=np.where(c[:,i]>c[:,j],-1,1).astype(np.int16)
    return np.sum(1<<c,axis=1).astype(np.int16),s
def prep(g):
    nodes,k=g
    terms={}
    for bits in product((0,1),repeat=k):
        arr=[];s=(-1)**sum(bits)
        for closed,l in nodes:
            seq=[2*i+j for i in closed for j in (0,1)]+[2*i+(bits[e]^v) for e,v,i in l]
            if len(set(seq))!=len(seq):break
            s*=sg(seq);arr.append(tuple(sorted(seq)))
        else:
            w=tuple(arr);terms[w]=terms.get(w,0)+s
    out=[]
    for w,c in terms.items():
        if not c:continue
        ix=[];z=c
        for seq in w:
            ids,s=index(seq);ix.append((len(seq),ids));z=z*s
        out.append((ix,z))
    return out
def values(terms,rows):
    v=0
    for ix,s in terms:
        w=s
        for n,ids in ix:w=w*rows[n][ids]%P
        v=v+w
    return np.broadcast_to(np.asarray(v%P,dtype=np.int16),(len(pm),)).copy()
def templates(heights,s,cnt,rng,rows):
    gs=[];ts=[];seen=set()
    for trial in range(15000):
        g=graph(heights,s,rng)
        if g is None:continue
        tt=prep(g)
        if not tt or len(tt)>28:continue
        v=values(tt,rows)
        if not np.any(v):continue
        # Orbit moments distinguish tensors up to global scale, relative relabelling and signs.
        sm=[int(np.sum(v.astype(np.int64)**k)%P) for k in (1,2,3,4)]
        if not any(sm[1:]):continue
        k=next(i+1 for i,x in enumerate(sm) if x)
        sig=tuple(pow(x,k,P)*pow(sm[k-1],-(i+1),P)%P for i,x in enumerate(sm))
        if sig in seen:continue
        seen.add(sig);gs.append(g);ts.append(tt)
        if len(gs)==cnt:break
        if s==0 and trial>500 and len(gs)>=6:break
    return gs,ts
def test(spec='211',n=520,ncols=2200,verify=False):
    path=root/('B5-raw-six-'+spec+'.json')
    hs=[4+sum(int(c)>j for c in spec) for j in range(int(spec[0]))]
    rng=random.Random(8542380+int(spec));sample=next(f for s in range(61200,61400) if (f:=flags(s)) is not None)
    if verify:
        rec=json.loads(path.read_bytes());gs=rec['templates'];ts=[[prep(g) for g in gset] for gset in gs];pats=rec['patterns']
        selected=[r[1] for r in rec['pivots']]
        pats=[pats[i] for i in selected];seeds=[r[0] for r in rec['pivots']]
    else:
        gt=[templates(hs,s,cnt,rng,sample[1][0]) for s,cnt in enumerate((9,22,18))]
        gs=[v[0] for v in gt];ts=[v[1] for v in gt]
        print('template counts',list(map(len,gs)),flush=True);assert all(gs)
        pats=[]
        for i in range(ncols):
            a,b=[(0,0),(0,1),(1,1),(0,2)][i%4]
            ia=rng.randrange(len(gs[a]));ib=rng.randrange(len(gs[b]));per=rng.sample(range(7),7)
            pats.append((a,ia,b,ib,per,[rng.randrange(21) for _ in range(2-a-b)]))
        seeds=range(61250,61250+n+180)
        rec=dict(shape=spec,templates=gs,patterns=pats,pivots=[])
    groups=[]
    permi=perm_indices()
    for i in range(0,len(pats),45):
        pp=pats[i:i+45]
        a,b,mx=zip(*[(sum(map(len,gs[:x]))+j,sum(map(len,gs[:y]))+k,m) for x,j,y,k,_,m in pp])
        q=np.array([permi(w) for _,_,_,_,w,_ in pp])
        groups.append((np.array(a),np.array(b),q,mx))
    piv={};seen=0;last=0
    for s in seeds:
        ff=flags(s)
        if ff is None:continue
        ms,z=ff
        x,y=[np.array([values(t,r) for tt in ts for t in tt],dtype=np.int32) for r in z]
        mass=ms[emap.T];out=[]
        for a,b,q,es in groups:
            v=(x[a]*y[b[:,None],q]+y[a]*x[b[:,None],q])%P
            for j,ed in enumerate(es):
                for e in ed:v[j]=v[j]*mass[:,e]%P
            out.extend(v.sum(axis=1)%P)
        w=np.array(out,dtype=np.int64)
        for i,r in piv.items():
            if w[i]:w=(w-w[i]*r)%P
        nz=np.flatnonzero(w)
        if len(nz):
            k=int(nz[0]);d=int(w[k]);piv[k]=w*pow(d,-1,P)%P
            if verify:assert k==len(piv)-1 and d==rec['pivots'][k][2]
            else:rec['pivots'].append((s,k,d))
            last=seen
        seen+=1
        if not verify and (seen%20==0 or seen-last>=12 or len(piv)>=n):
            path.write_text(json.dumps(rec,separators=(',',':')))
            print(spec,seen,len(piv),flush=True)
        if not verify and (seen-last>=12 or len(piv)>=n):break
    if verify:print('verified',spec,len(piv),flush=True)
    return len(piv)
if __name__=='__main__':test(*(sys.argv[1:2] or ['211']))
