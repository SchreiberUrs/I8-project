"""Generic five-plane highest-flag evaluation compared with all split-frame observations."""
from itertools import product
import sys,json,random
from functools import cache
import numpy as np
import B5_sixplane_raw as A
import B5_fourspan_mixed as M
from seven_gram_crossed_cartan import exterior_row
P=M.P
class Generic:
    def __init__(self,nu,n):
        ht=[4+sum(h>j for h in nu) for j in range(nu[0])]
        self.types=ht
        acc={h:[] for h in set(ht+[2,4])}
        for seed in range(72190,74190):
            data=A.flags(seed)
            if data is None:continue
            ms,flags=data
            ll=A.fixture(seed,True)[2]
            O=np.array(A.K.J4)
            for h in acc:
                if h==2:
                    b=sum(int(O[i,j])*exterior_row(ll[[i,j]]) for i in range(4) for j in range(i+1,4) if O[i,j])%P
                else:b=flags[0][h]
                acc[h].append(b)
            if len(acc[2])>=n:break
        self.a={h:np.array(b,dtype=np.int16).T.copy() for h,b in acc.items()}
        self.n=n
    @cache
    def value(self,h,seq):
        ids,s=A.index(seq)
        return (self.a[h][ids]*s[:,None]).astype(np.int32)
    def eval(self,c):
        nodes,num,ed=c
        hs=self.types+[4 if l else 2 for l,*_ in nodes[len(self.types):]]
        terms={}
        for bits in product((0,1),repeat=num):
            w=[];s=(-1)**sum(bits)
            for h,(_,_,cl,sl) in zip(hs,nodes):
                v=[2*i+b for i in cl for b in (0,1)]+[2*i+(bits[k]^rev) for k,rev,i in sl]
                if len(set(v))!=len(v):break
                s*=A.sg(v);w.append((h,tuple(sorted(v))))
            else:
                key=tuple(sorted(w));terms[key]=terms.get(key,0)+s
        m=np.ones((5040,self.n),dtype=np.int32)
        for e in ed:
            seq=tuple(2*i+b for i in sorted(e) for b in (0,1))
            m=-m*self.value(4,seq)%P
        out=np.zeros(self.n,dtype=np.int64)
        for word,s in terms.items():
            if not s:continue
            vec=m
            for h,seq in word:vec=vec*self.value(h,seq)%P
            out=(out+s*vec.sum(axis=0))%P
        return out
def run(label,N,lim):
    nu=tuple(map(int,label)); sz=next(x['dimension'] for x in json.loads((M.F.ARCH/'seven-gram-leading-exact.json').read_bytes())['labels'] if tuple(x['shape'])==nu)
    generic=Generic(nu,N)
    print('generic ready',label,'O',np.array(A.K.J4).tolist(),flush=True)
    # Independent pure leading test values, each on identical graphs.
    signs=M.exts[M.order.index(nu)].split(',')
    tab=M.F.fixture(min(sz,60)+2)
    from B5_fourspan_joint import retarget
    signs=[tuple(1 if l=='p' else -1 for l in s) for s in signs]
    def ext(c):
        v=[]
        for e in signs:
            t=retarget(nu,c,e);w=None if t is None else M.F.evaluate(M.F.terms(t),c[2],tab)
            v.append(np.zeros(min(sz,60)+2,np.int64) if w is None else w)
        return np.concatenate(v)
    piv={};gv={};ex={}
    def add(v,p):
        for i,w in p.items():
            if v[i]:v=(v-int(v[i])*w)%P
        nz=np.flatnonzero(v)
        if len(nz):
            i=int(nz[0]);p[i]=v*pow(int(v[i]),-1,P)%P
    base=[];seen=set()
    for p in sorted(M.F.root.glob('B5-4D-*'+label+'*.json')):
        r=json.loads(p.read_bytes())
        if tuple(r.get('nu',[]))!=nu:continue
        for c in r.get('columns',[]):
            c=c.get('tensor')
            if c and str(c) not in seen:base.append(c);seen.add(str(c))
    rng=random.Random(529754)
    for i in range(len(base)+lim):
        c=base[i] if i<len(base) else M.F.candidate(nu,rng.choice(signs),rng)
        if not c or c[1]>7:continue
        v=generic.eval(c);w=ext(c)
        add(v,gv);add(w,ex);add(np.concatenate((v,w)),piv)
        if i%15==0 or len(piv)>sz or i==len(base)+lim-1:print(label,i,'generic',len(gv),'four',len(ex),'joint',len(piv),'cap',sz,flush=True)
        if len(piv)>sz:break
if __name__=='__main__':run(sys.argv[1],int(sys.argv[2]),int(sys.argv[3]))
