"""Joint restrictions at nonextremal weights, with lower-label nuisance columns eliminated."""
from collections import Counter,defaultdict
from itertools import combinations, product
from functools import cache
from pathlib import Path
import random,sys,json
import numpy as np
import B5_fourspan_sections as F
import B5_fourspan_lowering as L
from B5_fourspan_joint import retarget
from geometric_trace_map import rr
P=F.P
order=[(0,0,0),(1,1,0),(2,2,0),(3,1,0),(4,0,0),(3,2,1),(3,3,0),(4,1,1),(4,2,2),(4,4,0)]
exts=['ppp','pmp','pmp,ppp','ppp','ppp','ppm,pmm','pmp','ppm','ppp','ppp']
wtset=[(0,0,0),(1,0,-1),(2,-1,-1),(2,1,1),(2,0,-2),(2,2,0),(3,1,0),(4,0,0),(3,0,-3)]
def forms(nu,wt):
    blocks=[];keys=set()
    for v in order[:order.index(nu)+1]:
        bs,m,A=L.coeff_matrix(v,wt,low=True)
        blocks.append((m,A));keys.update(m)
    if not bs or not len(m):return []
    keys=sorted(keys);ids={k:i for i,k in enumerate(keys)}
    big=[]
    for m,A in blocks:
        z=np.zeros((len(keys),A.shape[1]),dtype=np.int64)
        if m:z[[ids[k] for k in m]]=A
        big.append(z)
    n=big[-1].shape[1];mat=np.column_stack(big);cut=mat.shape[1]-n
    vals,ci,_=rr(mat,P)
    count=sum(i<cut for i in ci);vals=vals[count:len(ci),cut:]
    result=[]
    for row in vals:
        vec=[]
        for g in row.reshape(-1,len(bs)):
            r={}
            for v,b in zip(g,bs):
                if v:
                    for k,c in b.items():L.E.add(r,k,int(v)*c)
            vec.append(r)
        result.append(vec)
    return result

def tables(n):
    zs=[];ys=[]
    for seed in range(89801,89801+n):
        rng=np.random.default_rng(seed)
        while True:
            z=rng.integers(0,P,(7,7));r,ci,_=rr(np.column_stack((z,np.eye(7,dtype=np.int64))),P)
            if ci[:7]==list(range(7)):break
        y=r[:,7:].T
        assert np.array_equal(y@z.T%P,np.eye(7,dtype=np.int64))
        zs.append(z);ys.append(y)
    @cache
    def factor(side,test,legs):
        rows=[0,1] if side==0 else [6,5]
        rows +=[i+2 for i in range(3) if test>>i&1]
        k=len(rows);assert k==len(legs)
        U=F.sets[k]
        A=np.array([[F.det(z[np.ix_(rows,c)],P) for z in (zs if side==0 else ys)] for c in U],dtype=np.int16)
        ph,perm=F.orbit(legs)
        return (A[perm]*ph[:,None]).astype(np.int16)
    return factor

def layout(cand,profile):
    nodes,ne,ed=cand;choices=[]
    for i,(l0,r0,c,slots) in enumerate(nodes):
        l,r=(profile[i] if i<len(profile) else (l0,r0));cs=[]
        if len(c)>min(l,r):return {}
        for bits in product((0,1),repeat=len(slots)):
            if (l and bits.count(0)!=l-len(c)) or (not l and len(set(bits))!=1):continue
            labels=[list(c),list(c)];mask=val=0
            for b,(k,rev,j) in zip(bits,slots):
                mask|=1<<k;val|=(b^rev)<<k;labels[b].append(j)
            if any(len(set(w))!=len(w) for w in labels):continue
            s=F.sgn([x for j in c for x in (0,1)]+list(bits))*F.sgn(labels[0])*F.sgn(labels[1])
            word=tuple((i if i<len(profile) else -1,side,tuple(sorted(a))) for side,a in enumerate(labels) if a)
            cs.append((mask,val,s,word))
        if not cs:return {}
        choices.append(cs)
    choices.sort(key=len)
    ans=Counter()
    def visit(i,known,v,s,w):
        if i==len(choices):
            ans[tuple(sorted(w))]+=s*(-1)**v.bit_count();return
        for m,h,c,t in choices[i]:
            if not (v^h)&m&known:visit(i+1,known|m,v|h,s*c,w+t)
    visit(0,0,0,1,())
    return {k:c for k,c in ans.items() if c}
class Mixed:
    def __init__(self,nu,N,ws):
        self.nu=nu;self.n=N;self.fac=tables(N);self.form=[]
        for wt in ws:self.form.extend(forms(nu,wt))
        self.keys=sorted({k for row in self.form for f in row for k in f})
        self.profiles=defaultdict(list)
        for idx,key in enumerate(self.keys):
            masks=tuple((s&7,s>>3) for s in key)
            prof=tuple((2+x.bit_count(),2+y.bit_count()) for x,y in masks)
            self.profiles[prof].append((idx,masks))
        self.maps=np.array([[[col.get(k,0) for k in self.keys] for col in row] for row in self.form],dtype=np.int64)
        print('mixed weight forms',len(self.form),'tensor slots',len(self.keys),'flag points',N,flush=True)
    def evaluate(self,cand):
        values=np.zeros((len(self.keys),self.n),dtype=np.int64)
        for prof,entries in self.profiles.items():
            terms=layout(cand,prof)
            if not terms:continue
            # Cache repeated partial products at each determinant and multiply the remaining independent factors.
            for word,s in terms.items():
                fixed=[(side,0,legs) for j,side,legs in word if j<0]
                fixed +=[(side,0,tuple(e)) for e in cand[2] for side in (0,1)]
                c0=np.full((5040,self.n),s%P,dtype=np.int32)
                for f in fixed:c0=c0*self.fac(*f)%P
                splits=[[(side,legs) for i,side,legs in word if i==j] for j in range(self.nu[0])]
                data=[]
                for j,items in enumerate(splits):
                    d={}
                    for pair in {m[j] for _,m in entries}:
                        w=1
                        for side,legs in items:w=w*self.fac(side,pair[side],legs).astype(np.int32)%P
                        d[pair]=w
                    data.append(d)
                for ix,m in entries:
                    w=c0
                    for j,pair in enumerate(m):w=w*data[j][pair]%P
                    values[ix]=(values[ix]+w.sum(axis=0))%P
        return (self.maps@values%P).transpose(1,0,2).reshape(self.maps.shape[1],-1)
def run(nu,N,lim,mode='full',prefix=None):
    signs=exts[order.index(nu)].split(',')
    eps=[tuple(1 if s=='p' else -1 for s in spec) for spec in signs]
    es=[];nflag=[]
    for spec,e in zip(signs,eps):
        path=F.root/('B5-4D-'+''.join(map(str,nu))+'-'+spec+'.json')
        if not path.exists():continue
        j=json.loads(path.read_bytes());nflag.append(j['cap']+3);es.append((e,j['columns']))
    assert len(es)==len(eps)
    table=F.fixture(max(nflag))
    ex_sig={tuple(sorted((x*y for x,y in zip(nu,e)),reverse=True)) for e in eps}
    ws=[w for w in wtset if w not in ex_sig and L.valid(nu,w)]
    mx=Mixed(nu,N,ws)
    copies=mx.maps.shape[1];piv={}
    def row(c):
        ext=[]
        for (e,cs),n in zip(es,nflag):
            tensor=retarget(nu,c,e)
            v=None if not tensor else F.evaluate(F.terms(tensor),c[2],table)
            ext.append(np.zeros(n,dtype=np.int64) if v is None else v[:n])
        ex=np.concatenate(ext);ez=np.zeros((copies,copies*len(ex)),dtype=np.int64)
        for i in range(copies):ez[i,i*len(ex):(i+1)*len(ex)]=ex
        return np.column_stack((ez,mx.evaluate(c)))
    def add(v):
        for k,w in piv.items():
            if v[k]:v=(v-v[k]*w)%P
        nz=np.flatnonzero(v)
        if not len(nz):return None
        k=int(nz[0]);a=int(v[k]);piv[k]=v*pow(a,-1,P)%P
        return [k,a]
    name=('B5-4D-mixed2-' if nu in ((3,3,0),(3,2,1)) else 'B5-4D-mixed-')+''.join(map(str,nu))+'-'+str(N)
    if prefix is not None:name=prefix+''.join(map(str,nu))+'-'+str(N)
    path=F.root/(name+'.json')
    rec=json.loads(path.read_bytes()) if path.exists() else dict(nu=nu,flags=N,columns=[],tried=0)
    for col in rec['columns']:
        mat=row(col['tensor'])
        for i,k,a in col['pivots']:assert add(mat[i])==[k,a]
    if mode=='verify':return len(piv)
    base=[];seen=set()
    for e,cs in es:
        for col in cs:
            c=col['tensor'];key=str(c)
            if key not in seen:base.append(c);seen.add(key)
    rng=random.Random(98021+sum(nu))
    target=next(x['dimension'] for x in json.loads((F.ARCH/'seven-gram-leading-exact.json').read_bytes())['labels'] if tuple(x['shape'])==nu)*copies
    allsigns=[e for e in product((1,-1),repeat=3) if sum(a*b for a,b in zip(nu,e))%4==0]
    for s in range(len(base)+lim):
        c=base[s] if s<len(base) else F.candidate(nu,rng.choice(allsigns),rng)
        if s<rec['tried']:continue
        if c and (s<len(base) or len(c[0])-len(c[2])<12):
            rs=[]
            for i,v in enumerate(row(c)):
                val=add(v)
                if val:rs.append([i,*val])
            if rs:rec['columns'].append(dict(tensor=c,pivots=rs))
        if s%20==0 or len(piv)==target or s+1==len(base)+lim:
            rec['tried']=s+1;path.write_text(json.dumps(rec,separators=(',',':')))
            print(name,s,len(piv),'of',target,flush=True)
        if len(piv)==target:break
    return len(piv)
if __name__=='__main__':
    for spec in sys.argv[1:]:
        n,z,t=spec.split(':');run(tuple(map(int,n)),int(z),int(t))
