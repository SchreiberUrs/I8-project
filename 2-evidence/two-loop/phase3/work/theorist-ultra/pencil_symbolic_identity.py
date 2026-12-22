"""Expand all contracted physical binary and sewn graphs as scalar-jet monomials, in the two-pencil and rank-three strata."""
from clebsch_jet_probe import np,hc,pairs,dual,sgn,cuts,upper_graphs,source_graphs
from pencil_physical_relation import OUT
from collections import Counter,defaultdict
from itertools import combinations_with_replacement,product
from functools import cache
from time import monotonic
from hashlib import sha256
from math import factorial,prod
import json,sys
@cache
def bag(code):
    return tuple(i for i in range(4) for _ in range((code>>(3*i))&7))
def enc(I):return sum(1<<(3*i) for i in I)
def decomp(k,n):return tuple((k>>(8*j))&255 for j in range(n))
class Stratum:
    def __init__(self,kind):
        self.kind=kind;M=kind=='mixed'
        self.labels=[('F',I) for d in range(3 if M else 2,8 if M else 7) for I in combinations_with_replacement(range(4 if M else 3),d) if not M or (any(i%2 for i in I) and any(i%2==0 for i in I))]
        if not M:self.labels += [(q,I) for q in range(3) for d in range(2,7) for I in combinations_with_replacement(range(3),d)]
        self.ix={a:j for j,a in enumerate(self.labels)}
        letters=[(i,j) for i in range(4 if M else 3) for j in range(4 if M else 3) if (i%2!=j%2 if M else i!=j)]
        Z=np.indices((len(letters),)*6,dtype=np.uint8).reshape(6,-1)
        self.N=Z.shape[1];self.ch=Z
        self.val=np.array([[1<<(3*i),1<<(3*j)] for i,j in letters],np.uint16)[Z].transpose(0,2,1).reshape(12,-1)
        signs=[];reads=[]
        # Self-dual conversion here is ordinary complementary-index contraction, including the orientation sign.
        for a,b in letters:
            j=pairs.index(tuple(sorted((a,b))));l=dual[j];i,k=pairs[l]
            fac=(1 if a<b else -1)*int(sgn[l]);w=(i,k) if M else (i,)
            if M and i%2:fac=-fac
            if not M:assert k==3
            signs.append(fac);reads.append(enc(w))
        self.sign=np.prod(np.array(signs,np.int8)[Z],axis=0,dtype=np.int16);self.shift=np.array(reads,np.uint16)[Z]
        self.lut=np.zeros(4097,np.uint8)
        for (tag,I),j in self.ix.items():
            if tag=='F':self.lut[enc(I)]=j
        self.codes=sorted({enc(c) for d in range(1,7) for c in combinations_with_replacement(range(4 if M else 3),d)})
        self.short=np.zeros(4097,np.uint8)
        for i,c in enumerate(self.codes):self.short[c]=i
    @cache
    def component(self,I,j):
        # Components of J, the dual of the physical two-form. Component j participates in omega(J,J').
        k=dual[j];a,b=pairs[k];s=int(sgn[k]);m=self.kind=='mixed'
        if m:
            if a%2==b%2:return ()
            return ((self.ix['F',tuple(sorted(I+(a,b)))],s*(1 if a%2==0 else -1)),)
        if b==3:return ((self.ix['F',tuple(sorted(I+(a,)))],s),)
        return ((self.ix[b,tuple(sorted(I+(a,)))],s),(self.ix[a,tuple(sorted(I+(b,)))],-s))
    @cache
    def root(self,r,t):
        p=Counter();I=bag(self.codes[r])
        # t=-1 is the proper Leibniz binary; compute twice the polynomial in both cases.
        spl=cuts(I) if t<0 else ((I,bag(self.codes[t]),2),)
        for X,Y,m in spl:
            if not X or not Y:continue
            for j in range(6):
                for a,s in self.component(X,j):
                    for b,v in self.component(Y,dual[j]):
                        p[tuple(sorted((a,b)))]+=m*int(sgn[j])*s*v
        return [(a,b,c) for (a,b),c in p.items() if c]
    def expand_graph(self,g,sewn):
        idx=(0,1,3,4,5,6) if sewn else tuple(range(6))
        x=np.empty((self.N,6),np.uint8)
        def at(s):
            jj=[i for i,d in enumerate(g) if d==s]
            assert jj
            return sum((self.val[i] for i in jj[1:]),self.val[jj[0]])
        for j,s in enumerate(idx):x[:,j]=self.lut[at(s)+self.shift[j]]
        x.sort(axis=1)
        z=x[:,0].astype(np.uint64)
        for j in range(1,6):z|=x[:,j].astype(np.uint64)<<(8*j)
        r=self.short[at(2 if sewn else 6)];z|=r.astype(np.uint64)<<48
        if sewn:z|=(1+self.short[at(7)].astype(np.uint64))<<56
        vals,ix=np.unique(z,return_inverse=True);co=np.bincount(ix,weights=self.sign).astype(np.int64);keep=co!=0
        return vals[keep].tolist(),co[keep].tolist()
    def assemble(self,spec):
        second=defaultdict(dict);st=monotonic()
        for k,(g,co,sewn) in enumerate(spec):
            v,w=self.expand_graph(g,sewn)
            for h,c in zip(v,w):
                tag=h>>48;key=h&((1<<48)-1);d=second[tag];d[key]=d.get(key,0)+co*c
            if (k+1)%100==0:print(self.kind,'contracted words',k+1,'elapsed',round(monotonic()-st,1),flush=True)
        out={};processed=0
        for tag,inter in second.items():
            r=tag&255;t=(tag>>8)-1;p=self.root(r,t)
            for key,v in inter.items():
                if not v:continue
                m=decomp(key,6)
                for a,b,c in p:
                    word=tuple(sorted(m+(a,b)));out[word]=out.get(word,0)+c*v
                processed+=1
        digest=sha256()
        nonzero={w:v for w,v in out.items() if v}
        for w in sorted(out):digest.update((','.join(map(str,w))+'='+str(out[w])+'\n').encode('ascii'))
        print(self.kind,'interior keys surviving',processed,'final monomials',len(out),'nonzero',len(nonzero),'seconds',round(monotonic()-st,1),flush=True)
        return nonzero,dict(interior_survivors=processed,visited_monomials=len(out),nonzero_coefficients=len(nonzero),coefficient_stream_sha256=digest.hexdigest(),seconds=round(monotonic()-st,1))
def spec():
    z=json.loads(OUT.read_bytes());c=list(map(int,z['raw_binary_coefficients']));y=int(z['source80_factor'])
    A=[(tuple(g),v,False) for g,v in zip(upper_graphs().reshape(-1,12),c) if v]
    S,W=source_graphs()
    return A+[(tuple(g),-w*y,True) for w,g in zip(W,S) if w]
def test(kind):
    from proper_binary import generic,proper
    st=Stratum(kind);G=upper_graphs().reshape(-1,12);S,W=source_graphs();A=generic(2,0,kind)
    z=proper(A,0);rng=np.random.default_rng(28673);from clebsch_jet_probe import inds
    D={I:rng.integers(-2,3,(2,4),dtype=np.int64) for d in range(1,9) for I in inds(d)}
    vals=[int(D[I][0,0 if kind=='mixed' else (3 if t=='F' else t)]) for t,I in st.labels]
    for j in (0,261,724):
        out,_=st.assemble([(tuple(G[j]),1,False)]);assert sum(c*prod(vals[i] for i in w) for w,c in out.items())==2*z[0,j]
    out,_=st.assemble([(tuple(g),w,True) for g,w in zip(S,W) if w]);assert sum(c*prod(vals[i] for i in w) for w,c in out.items())==2*z[0,-1]
    print(kind,'independent exact scalar substitution verified',flush=True)
def run(kind,save):
    st=Stratum(kind);terms=spec();nonzero,res=st.assemble(terms);assert not nonzero,list(nonzero.items())[:3]
    res.update(kind=kind,scalar_variables=len(st.labels),oriented_assignments_per_word=st.N,weighted_graphs=len(terms),relation_sha256=sha256(OUT.read_bytes()).hexdigest())
    if save:(hc.HERE/(('pencil-and-five-symbolic-' if '--five' in sys.argv else 'pencil-symbolic-')+kind+'.json')).write_text(json.dumps(res,indent=2)+'\n',encoding='ascii')
if __name__=='__main__':
    kind=sys.argv[1]
    if '--test' in sys.argv:test(kind)
    else:run(kind,'--save' in sys.argv)
