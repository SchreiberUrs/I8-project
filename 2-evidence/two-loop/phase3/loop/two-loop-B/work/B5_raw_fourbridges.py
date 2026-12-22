"""Four interchiral Lorentz contractions on independent five-span flags."""
import json,random,sys
import numpy as np
import B5_raw_bridges as B
from B5_raw_bridges import A,P,K,emap,perm_indices,tensor
from seven_gram_hook_four_bridges import tensors
def setup_two():
    one=json.loads((A.root/'B5-raw-six-211.json').read_bytes())
    two=json.loads((A.root/'B5-raw-hook-bridges-250.json').read_bytes())
    base=B.setup_old(one);p0=len(one['pivots']);inds=[r[1] for r in two['pivots']]
    widths=np.cumsum([p0]+[len(c[-1]) for c in two['patterns']])
    per=perm_indices();O=np.array(K.J4,dtype=np.int32)
    idx=np.searchsorted(widths,inds,side='right')
    sel=np.asarray(inds)
    pats=[]
    for a in sorted(set(idx)-{0}):
        i,j,s,d,ed=two['patterns'][a-1];loc=np.flatnonzero(idx==a)
        pats.append((loc,i,j,per(s),d,[ed[k-widths[a-1]] for k in sel[loc]]))
    def row(l,z,m):
        w=np.zeros(len(inds),dtype=np.int64)
        ids=np.flatnonzero(idx==0);w[ids]=base(z,m)[sel[ids]]
        t=[[tensor(l,v,e).astype(np.int32) for e in two['ends']] for v in z]
        dual=[[((O@a@O.T)%P).astype(np.int32) for a in side] for side in t]
        for loc,i,j,q,s,ed in pats:
            x=0
            for h in (0,1):
                y=dual[1-h][j]
                if s:y=y.transpose(0,2,1)
                x+=np.einsum('pij,pij->p',t[h][i],y[q],dtype=np.int32)
            w[loc]=(x%P)@m[:,ed]%P
        return w
    return row,len(inds)
def solve(n=65,limit=465,verify=0):
    dest=A.root/('B5-raw-fourbridges-'+str(n)+'.json')
    base,nb=setup_two();per=perm_indices()
    rng=random.Random(741553)
    pa=[rng.sample(range(7),7) for _ in range(n)]
    pb=[rng.sample(range(7),7) for _ in range(n)]
    pats=[(rng.randrange(n),rng.randrange(n),rng.sample(range(7),7)) for _ in range(n*26)]
    ar=[per(s) for s in pa];br=[per(s) for s in pb]
    ix,jx,qs=map(np.array,zip(*[(i,j,per(s)) for i,j,s in pats]));pp=np.arange(5040)
    rec=dict(triples=pa,singles=pb,patterns=pats,pivots=[])
    if verify:
        rec=json.loads(dest.read_bytes());seeds=[p[0] for p in rec['pivots']];target=[p[1] for p in rec['pivots']]
    else:seeds=range(61250,62250)
    piv={};last=0;seen=0
    for seed in seeds:
        ff=B.sample(seed)
        if ff is None:continue
        ms,l,z=ff;mass=ms[emap.T]
        core=base(l,z,mass);t=[tensors(l,w) for w in z]
        av=[];bv=[]
        for h in (0,1):
            x,y=t[h][0],t[1-h][1];u,v=t[h][2],t[1-h][3]
            av.append(np.array([np.einsum('pi,pi->p',x,y[q],dtype=np.int32)%P for q in ar],dtype=np.int32))
            bv.append(np.array([np.einsum('pi,pi->p',u,v[q],dtype=np.int32)%P for q in br],dtype=np.int32))
        samples=[]
        for i in range(0,len(ix),56):
            sl=slice(i,i+56)
            val=sum((av[h][ix[sl]]*bv[h][jx[sl,None],qs[sl]]).sum(axis=1) for h in (0,1))
            samples.append(val%P)
        w=np.concatenate([core,*samples]).astype(np.int64)
        if verify:w=w[target]
        for k,r in piv.items():
            if w[k]:w=(w-w[k]*r)%P
        nz=np.flatnonzero(w)
        if len(nz):
            k=int(nz[0]);d=int(w[k]);piv[k]=w*pow(d,-1,P)%P;last=seen
            if verify:assert k==len(piv)-1 and d==rec['pivots'][k][2]
            else:rec['pivots'].append([seed,k,d])
        seen+=1
        if not verify and (seen%25==0 or seen-last>=12 or len(piv)>=limit):
            dest.write_text(json.dumps(rec,separators=(',',':')));print('four bridges',seen,len(piv),flush=True)
        if not verify and (seen-last>=12 or len(piv)>=limit):break
    return len(piv)
if __name__=='__main__':print(solve(*map(int,sys.argv[1:])),flush=True)
