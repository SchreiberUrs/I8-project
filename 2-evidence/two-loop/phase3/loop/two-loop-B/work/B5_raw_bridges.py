"""Five-span independent-flag certificates for the six-dimensional chiral-hook sector."""
import json,random,sys
from functools import cache
from itertools import combinations
import numpy as np
import B5_sixplane_raw as A
from seven_gram_hook_bridges import tensor
from seven_gram_two_triples import ker,K,fixture,P
from seven_gram_crossed_cartan import exterior_row
from seven_gram_symmetric_cartan import perm_indices
from seven_corner_terminal_rank import emap
def sample(seed):
    t=fixture(seed,True)
    if t is None:return
    masses,_,l,_=t
    J=np.kron(np.eye(7,dtype=np.int64),K.J2)
    z=[]
    for c in (555893,834782):
        rng=np.random.default_rng(seed+c);w=l
        for _ in range(3):
            b=ker(w@J);w=np.vstack((w,rng.integers(0,P,len(b))@b%P))
        assert not np.any(w@J@w.T%P) and len(ker(w))==7
        z.append(w)
    return masses,l,z
def make(n,old):
    rng=random.Random(789244)
    ends=((4,5,6),(0,4,6),(0,1,4),(3,4,5),(3,4,1),(0,1,2),(0,4,1),(0,1,3),(4,5,3))
    per=perm_indices()
    pats=[]
    for _ in range(n):
        x,y=rng.choices(range(len(ends)),k=2)
        seq=rng.sample(range(7),7);swap=rng.randrange(2);edges=rng.sample(range(21),12)
        pats.append((x,y,seq,swap,edges))
    return ends,pats,per
def setup_old(old):
    gs=old['templates'];ts=[[A.prep(g) for g in gset] for gset in gs]
    prs=perm_indices();pp=[old['patterns'][d[1]] for d in old['pivots']]
    a,b,ms=zip(*[(sum(map(len,gs[:x]))+j,sum(map(len,gs[:y]))+k,m) for x,j,y,k,_,m in pp])
    q=np.array([prs(w) for _,_,_,_,w,_ in pp])
    def rows(z,mass):
        mats=[{h:exterior_row(w[:h]) for h in range(4,8)} for w in z]
        x,y=[np.array([A.values(t,r) for tt in ts for t in tt],dtype=np.int32) for r in mats]
        v=(x[a,]*y[np.array(b)[:,None],q]+y[a,]*x[np.array(b)[:,None],q])%P
        for j,ed in enumerate(ms):
            for e in ed:v[j]=v[j]*mass[:,e]%P
        return v.sum(axis=1)%P
    return rows
def solve(n=192,limit=460,verify=False):
    dest=A.root/('B5-raw-hook-bridges-'+str(n)+'.json')
    old=json.loads((A.root/'B5-raw-six-211.json').read_bytes());base=setup_old(old)
    ends,pats,per=make(n,old); O=np.array(K.J4,dtype=np.int32)
    widths=[len(old['pivots'])]+[len(p[-1]) for p in pats]
    if verify:
        rec=json.loads(dest.read_bytes());seeds=[p[0] for p in rec['pivots']]
        target=[p[1] for p in rec['pivots']]
    else:
        seeds=range(61250,62250);rec=dict(ends=ends,patterns=pats,pivots=[])
    # Precompute selections for the common Bose orbit and avoid repeated inversions.
    qs=[per(s) for _,_,s,_,_ in pats]
    piv={};last=0;seen=0
    for seed in seeds:
        ff=sample(seed)
        if ff is None:continue
        masses,l,z=ff;mass=masses[emap.T];out=[base(z,mass)]
        t=[[tensor(l,w,e).astype(np.int32) for e in ends] for w in z]
        dual=[[((O@v@O.T)%P).astype(np.int32) for v in side] for side in t]
        for (i,j,_,s,ed),q in zip(pats,qs):
            val=0
            for h in (0,1):
                v=dual[1-h][j]
                if s:v=v.transpose(0,2,1)
                val=val+np.einsum('pij,pij->p',t[h][i],v[q],dtype=np.int32)
            out.append((val%P)@mass[:,ed]%P)
        w=np.concatenate(out).astype(np.int64)%P
        if verify:w=w[target]
        for k,r in piv.items():
            if w[k]:w=(w-w[k]*r)%P
        nz=np.flatnonzero(w)
        if len(nz):
            k=int(nz[0]);d=int(w[k]);piv[k]=w*pow(d,-1,P)%P
            if verify:assert [seed,k,d]==[seed,len(piv)-1,rec['pivots'][k][2]]
            else:rec['pivots'].append([seed,k,d])
            last=seen
        seen+=1
        if not verify and (seen%16==0 or seen-last>=12 or len(piv)>=limit):
            dest.write_text(json.dumps(rec,separators=(',',':')))
            print('bridge',n,seen,len(piv),flush=True)
        if not verify and (seen-last>=12 or len(piv)>=limit):break
    return len(piv)
if __name__=='__main__':print(solve(*map(int,sys.argv[1:])),flush=True)
