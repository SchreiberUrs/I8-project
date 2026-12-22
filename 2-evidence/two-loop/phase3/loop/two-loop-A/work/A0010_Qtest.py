"""Rational transpose of each 3330 source tester into all exterior
degrees and harmonic quartic coefficients. Six auxiliary variables encode
symmetric polarization; spacetime jets remain in a separate quotient."""
from A0010_Qgeom import *
from A0010_sew import V
from A0010_3210_transpose import unpack
from collections import Counter,defaultdict
from itertools import combinations_with_replacement
from math import prod,factorial
def cf(v):return fmpq(int(v.numerator),int(v.denominator))
def minors(K,j,i,r,s,words,b):
    hs=np.array([r(k,int(k==2)) for k in range(3)],dtype=object)
    red,p=R.reduce(hs,5);assert len(p)==3
    pref=R.det(hs[:,p])*(-1)**sum(v-k for k,v in enumerate(p))
    rest=[k for k in range(9) if k not in p];rows=[];ix={}
    def get(k,a,d):
        key=k,a,d
        if key not in ix:
            v=r(*key);q=(v-v[p]@red)[rest]
            ix[key]=len(rows);rows.append([K.convert(v) for v in q])
        return ix[key]
    seq={}
    for w in words:
        ids=[]
        for k in range(3,7):
            m=w>>(2*(k-3))&3
            ids.extend(get(k,a,m==3 and k in (i,j)) for a in (0,1) if m>>a&1)
        seq[w]=tuple(ids)
    det=K.determinants(np.array(rows,dtype=object))
    cols=[(0,1,*[2+a for a in seq0]) for seq0 in combinations(range(4),b)]
    out={}
    for w,inds in seq.items():
        assert len(inds)==len(cols[0])
        val=[det(inds,c) for c in cols]
        if b==3:
            q=[x*y for x,y in zip(val[::-1],[1,-1,1,-1])]
            val=[sum((q[a]*int(V.J.K.JR[a,h]) for a in range(4)),K.zero) for h in range(4)]
        pol=sum((v*y for v,y in zip(val,K.y)),K.zero)
        extra=s if i>=3 and (w>>(2*(i-3))&3) in (0,3) else 1
        out[w]=K.mul(pol,K.convert(pref*extra))
    return out
@cache
def harmonic(inds):
    # Integer-sparse version of the source Fischer projector and symplectic
    # star. The harmonic projection preserves the original six variables.
    quad={(0,5):1,(1,4):-1,(2,3):1}
    def times(a,b):
        z=Counter()
        for k,x in a.items():
            for t,y in b.items():z[tuple(sorted(k+t))]+=x*y
        return z
    def lap(a):
        z=Counter()
        for k,x in a.items():
            for (i,j),v in quad.items():
                if i in k and j in k:
                    h=list(k);h.remove(i);h.remove(j);z[tuple(h)]+=v*x*k.count(i)*k.count(j)
        return z
    ab=list(combinations(range(4),2));st=[]
    for pair in ab:
        m=15;sg=1
        for a in pair:
            g=(a+2)%4;sg*=(-1)**((m%(1<<g)).bit_count())*(1 if a<2 else -1);m^=1<<g
        st.append((ab.index(tuple(a for a in range(4) if m>>a&1)),sg))
    f={inds:Rat(1)};d=lap(f);z=Counter(f)
    for k,v in times(d,quad).items():z[k]-=v/5
    for k,v in times(times(lap(d),quad),quad).items():z[k]+=v/40
    ans=Counter()
    for k,v in z.items():
        v=Rat(v)/2;ans[k]+=v
        cs=[st[a] for a in k];ans[tuple(sorted(g for g,s in cs))]+=v*prod(s for g,s in cs)
    return ans
def tester(K,j,i,r,s,pre):
    weights=oneleg_weights(j);groups=[K.zero,K.zero,K.zero]
    for b,d in weights.items():
        if not d:continue
        X=minors(K,j,i,r,s,{a for w,v in d for a in w},b)
        @cache
        def pair(a,b):return K.mul(X[a],X[b])
        part=sum((K.mul(pair(w[0],w[1]),pair(w[2],w[3]))*cf(v) for w,v in d),K.zero)
        groups[min(b,4-b)]+=part
    tables=[]
    for b,p in enumerate(groups):
        raw=defaultdict(dict)
        pol=K.mul(p,K.convert(pre))/840
        for e,v in pol.terms():
            e=tuple(e);ix=e[:K.n];sp=e[K.n:]
            w=tuple(a for a,k in enumerate(sp) for _ in range(k));fac=factorial(4)//prod(factorial(k) for k in sp)
            raw[w][tuple(l-h for l,h in zip(K.caps,ix))]=v/fac
        if b==2 and raw:
            result={}
            for w in combinations_with_replacement(range(6),4):
                sums=Counter()
                for a,v in harmonic(w).items():
                    for k,coef in raw.get(a,{}).items():sums[k]+=cf(v)*coef
                for k,v in sums.items():
                    if v:result[k+tuple(w.count(i) for i in range(6))]=v
        else:result={k+tuple(w.count(i) for i in range(6)):v for w,ss in raw.items() for k,v in ss.items()}
        tables.append(result)
    return tables

