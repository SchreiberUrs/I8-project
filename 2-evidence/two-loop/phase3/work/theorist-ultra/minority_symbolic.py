"""Exact polynomial comparison on six common polarization representatives and two exceptional slots."""
from clebsch_jet_probe import np,hc,inds,cuts,pairs,dual,sgn,upper_graphs,source_graphs
from clebsch_exact_detector import input_columns
from fractions import Fraction as Q
from functools import cache
from itertools import product,permutations
from collections import Counter,defaultdict
from hashlib import sha256
from math import lcm,gcd,prod
from time import monotonic
import json,sys
def eps(p):return (-1)**sum(x>y for j,x in enumerate(p) for y in p[j+1:]) if len(set(p))==4 else 0
def code(I):return sum(1<<(3*i) for i in I)
@cache
def bag(m):return tuple(i for i in range(4) for j in range((m>>(3*i))&7))
def relation(multi):
    path=hc.HERE/('six-common-jets-exact.json' if multi and '--alternate' in sys.argv else 'two-color-jets-2-exact.json')
    a=json.loads(path.read_bytes());assert not a['adds'];x=[0]*375
    for j,v in zip(a['columns'],a['numerators']):x[j]=int(v)
    J,ds=input_columns();U=[[Q(v) for v in row] for row in hc.archive(hc.DUAL,'d2-section-columns.json')['primitive_constraint_columns']]
    for j in range(11):x[364+j]*=lcm(ds[j],*(r[j].denominator for r in U))//ds[j]
    c=list(map(int,J[:,:-1]@np.array(x,dtype=object)));de=int(a['denominator']);g=gcd(de,*c)
    return [v//g for v in c],de//g,sha256(path.read_bytes()).hexdigest()
class Symbol:
    def __init__(self,multi):
        self.multi=multi;self.total=(6,1,1) if multi else (6,2);z=np.indices((6,)*6,dtype=np.uint8).reshape(6,-1);self.N=z.shape[1]
        self.val=[];self.shift=[];self.sign=[]
        for p in range(len(self.total)):
            O=[(i,j) for i,j in product(range(4),repeat=2) if len({i,j,p})==3];K=[6-i-j-p for i,j in O]
            v=np.array([[1<<(3*i),1<<(3*j)] for i,j in O],np.uint16)
            self.val.append(v[z].transpose(0,2,1));self.shift.append(np.array([1<<(3*k) for k in K],np.uint16)[z])
            self.sign.append(np.array([eps((k,p,i,j)) for (i,j),k in zip(O,K)],np.int8)[z])
        self.basis=[I for d in range(2,7) for I in inds(d)];self.ix={I:j for j,I in enumerate(self.basis)}
        self.lut=np.zeros(4097,np.uint8)
        for I,j in self.ix.items():self.lut[code(I)]=j
        self.codes=[code(I) for d in range(1,7) for I in inds(d)];self.short=np.zeros(4097,np.uint8)
        for i,v in enumerate(self.codes):self.short[v]=i
    @cache
    def cases(self,sewn):
        out=[]
        for p,q in product(range(len(self.total)),repeat=2):
            if p==q or (not sewn and p>q):continue
            counts=[v-int(p==i)-int(q==i) for i,v in enumerate(self.total)]
            for colors in sorted(set(permutations(tuple(i for i,c in enumerate(counts) for _ in range(c))))):
                order=sorted(range(6),key=lambda j:colors[j]);sign=prod(self.sign[v][i].astype(np.int16) for i,v in enumerate(colors));out.append((p,q,colors,order,sign))
        return out
    def graph(self,g,sewn,weight,acc):
        ss=(0,1,3,4,5,6) if sewn else tuple(range(6));where=[[j for j,v in enumerate(g) if v==s] for s in ss+((2,7) if sewn else (6,))]
        for p,q,colors,order,sign in self.cases(sewn):
            def incoming(J):
                j=J[0];v=self.val[colors[j//2]][j//2,j%2]
                for j in J[1:]:v=v+self.val[colors[j//2]][j//2,j%2]
                return v
            a=np.stack([self.lut[incoming(where[j])+self.shift[colors[j]][j]] for j in order],axis=1)
            start=0
            for i in range(len(self.total)):
                n=colors.count(i)
                if n>1:a[:,start:start+n].sort(axis=1)
                start+=n
            z=np.zeros(self.N,np.uint64)
            for j in range(6):z|=a[:,j].astype(np.uint64)<<(8*j)
            z|=self.short[incoming(where[6])].astype(np.uint64)<<48
            if sewn:z|=(1+self.short[incoming(where[7])].astype(np.uint64))<<56
            u,k=np.unique(z,return_inverse=True);c=np.bincount(k,weights=sign).astype(np.int64);live=c!=0;out=acc[p,q]
            for j,v in zip(u[live].tolist(),c[live].tolist()):out[j]=out.get(j,0)+weight*v
    @cache
    def root(self,p,q,r,t):
        I=bag(self.codes[r]);D=cuts(I) if t<0 else ((I,bag(self.codes[t]),1),);O=Counter()
        a,b=[i for i in range(4) if i not in (p,q)]
        for X,Y,c in D:
            if not X or not Y:continue
            for i,j in ((a,b),(b,a)):
                l=self.ix[tuple(sorted(X+(i,)))];s=self.ix[tuple(sorted(Y+(j,)))];O[l,s]+=c*eps((i,p,j,q))
        return [(l,s,v) for (l,s),v in O.items() if v]
    def collect(self,acc):
        out={};ninter=0
        for (p,q),tab in acc.items():
            widths=[c-int(j==p)-int(j==q) for j,c in enumerate(self.total)];ends=np.cumsum([0]+widths).tolist()
            for w,c in tab.items():
                if not c:continue
                r=(w>>48)&255;t=(w>>56)-1;ninter+=1;w=w.to_bytes(8,'little')[:6]
                groups=[list(w[i:j]) for i,j in zip(ends,ends[1:])]
                for l,s,v in self.root(p,q,r,t):
                    groups[p].append(l);groups[q].append(s);word=bytes(k for L in groups for k in sorted(L));groups[p].pop();groups[q].pop()
                    out[word]=out.get(word,0)+c*v
        return out,ninter
def run(multi,save,test):
    st=monotonic();S=Symbol(multi);c,src,pin=relation(multi)
    if test:c=[int(i in (0,261,724)) for i in range(787)];src=3
    G=upper_graphs().reshape(-1,12);L,W=source_graphs();acc=defaultdict(dict);terms=[(tuple(g),v,False) for g,v in zip(G,c) if v]+[(tuple(g),-src*w,True) for g,w in zip(L,W) if w]
    for j,(g,w,b) in enumerate(terms):
        S.graph(g,b,w,acc)
        if (j+1)%100==0:print('columns',j+1,'seconds',round(monotonic()-st,1),flush=True)
    z,k=S.collect(acc);nz={a:v for a,v in z.items() if v}
    if test:
        if multi:from six_common_jets import raw,mod
        else:from two_color_jets import raw,mod
        rng=np.random.default_rng(78517);s={I:rng.integers(-1,2,(len(S.total),1),np.int64) for d in range(1,8) for I in inds(d)};vals=[[int(s[I][i,0]) for I in S.basis] for i in range(len(S.total))]
        group=[i for i,v in enumerate(S.total) for _ in range(v)];v=sum(c*prod(vals[g][i] for g,i in zip(group,w)) for w,c in nz.items())
        R=raw(1,0) if multi else raw(1,0,2);a=mod(R,1009)[-1,0];assert (v-sum(k*int(t) for k,t in zip(c,a[:-1]))+src*int(a[-1]))%1009==0
        print('control',multi,len(nz),v,'mod1009',v%1009,flush=True);return
    assert not nz,[(list(w),v) for w,v in list(nz.items())[:5]]
    rec=dict(polarizations=S.total,integer_relation_sha256=pin,raw_binary_nonzeros=sum(map(bool,c)),source80_factor=str(src),terms=len(terms),interior_survivors=k,visited_monomials=len(z),nonzero_coefficients=len(nz),elapsed_seconds=round(monotonic()-st,1))
    if save:(hc.HERE/('six-common-symbolic.json' if multi else 'two-color-62-symbolic.json')).write_text(json.dumps(rec,indent=2)+'\n',encoding='ascii')
    print(rec,flush=True)
if __name__=='__main__':run('--three' in sys.argv,'--save' in sys.argv,'--test' in sys.argv)
