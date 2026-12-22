"""Exact Fourier polynomial identity on all five generic momentum directions and all transverse two-form polarizations."""
from five_wave_ordinary import symbols,compile_pattern,ordered_words,source_graphs,features,sewn,evaluate,np,hc
from five_frequency_relation import OUT
from collections import Counter
from functools import cache
from itertools import permutations,product
from hashlib import sha256
from time import monotonic
import json,sys
def polynomial_features():
    _,labels,_,_=symbols();null=-1
    h=[[0 if i==j else null for j in range(4)] for i in range(4)]+[[1<<(3*(15+j)) for j in range(4)]]
    a=[];r=0
    for i in range(5):
        row=[]
        for j in range(4):
            if j==(i if i<4 else 0):row.append(null)
            else:row.append(1<<(3*r));r+=1
        a.append(row)
    def det(rows):
        c=Counter()
        for p in permutations(range(4)):
            v=[rows[i][p[i]] for i in range(4)]
            if min(v)>=0:c[sum(v)]+=(-1)**sum(x>y for j,x in enumerate(p) for y in p[j+1:])
        return {k:s for k,s in c.items() if s}
    @cache
    def raw(s,i,j):return det((h[s],a[s],h[i],h[j]))
    f=[{}]
    for tag,i,j in labels:
        if tag=='D':v=det((h[i],a[i],h[j],a[j]))
        else:
            v=Counter()
            for l,r,c in j:
                for k,z in raw(i,l,r).items():v[k]+=c*z
            v={k:c for k,c in v.items() if c}
        f.append(v)
    return f
def source_words(pat):
    _,_,t,d=symbols();w=np.array(ordered_words(pat),np.int16);ss=(0,1,3,4,5,6);S,W=source_graphs();out=Counter()
    for g,c in zip(S,W):
        if not c:continue
        F=np.stack([t[w[:,s],w[:,g[2*i]],w[:,g[2*i+1]]] for i,s in enumerate(ss)]+[d[w[:,2],w[:,7]]],axis=1)
        live=np.all(F!=0,axis=1);F=F[live];k=np.sort(abs(F),axis=1);v=np.sign(F).prod(axis=1)*c
        for q,x in zip(k,v):out[tuple(map(int,q))]+=int(x)
    return out
def expand(words,F):
    trie={}
    for w,c in words.items():
        if not c:continue
        ordered=sorted(w,key=lambda i:(-len(F[i]),i));node=trie
        for j in ordered[:-1]:node=node.setdefault(j,{})
        node[ordered[-1]]=c
    def visit(node):
        result={}
        for i,t in node.items():
            if type(t) is int:
                for k,a in F[i].items():result[k]=result.get(k,0)+t*a
            else:
                child=visit(t)
                for k,a in F[i].items():
                    for m,b in child.items():
                        h=k+m;result[h]=result.get(h,0)+a*b
        return {k:v for k,v in result.items() if v}
    return visit(trie)
def run(pat,save,test):
    st=monotonic();F=polynomial_features();keys,terms=compile_pattern(pat);source=source_words(pat)
    data=json.loads(OUT.read_bytes());c=list(map(int,data['raw_binary_coefficients']));target=int(data['source80_factor'])
    if test:
        c=[int(j in (5,27,183,527)) for j in range(787)];target=3
    vals=[0]*len(keys)
    for g,j,m in terms:vals[int(j)]+=c[int(g)]*int(m)
    words=Counter({tuple(map(int,k)):v for k,v in zip(keys,vals) if v})
    for w,s in source.items():words[w]-=target*s
    words={w:c for w,c in words.items() if c}
    print('contracted five-mode polynomial',pat,'nonzero abstract feature products',len(words),'seconds',round(monotonic()-st,1),flush=True)
    z=expand(words,F)
    if test:
        rng=np.random.default_rng(347);x=list(map(int,rng.integers(-2,3,19)));x[15:]=[1,2,-1,1]
        h=np.vstack((np.eye(4,dtype=np.int64),x[15:]));a=np.zeros((5,4),np.int64);q=0
        for i,j in product(range(5),range(4)):
            if j!=(i if i<4 else 0):a[i,j]=x[q];q+=1
        V=np.array([features(h,a)],np.int64);A=evaluate(keys,terms,V);Y=sewn(pat,V);expected=sum(s*int(v) for s,v in zip(c,A[0]))-target*int(Y[0]);actual=0
        for k,v in z.items():
            for j,a in enumerate(x):v*=a**((k>>(3*j))&7)
            actual+=v
        assert actual==expected,(actual,expected)
        print('independent substitution',actual,'monomials',len(z),flush=True);return
    assert not z,list(z.items())[:3]
    r=dict(pattern=pat,independent_variables=19,abstract_feature_products=len(words),surviving_monomials=len(z),relation_sha256=sha256(OUT.read_bytes()).hexdigest(),feature_stream_sha256=sha256(('\n'.join(','.join(map(str,w))+'='+str(words[w]) for w in sorted(words))+'\n').encode('ascii')).hexdigest(),elapsed_seconds=round(monotonic()-st,1))
    if save:(hc.HERE/('five-frequency-symbolic-'+''.join(map(str,pat))+'.json')).write_text(json.dumps(r,indent=2)+'\n',encoding='ascii')
    print(r,flush=True)
if __name__=='__main__':run(tuple(map(int,sys.argv[1])),'--save' in sys.argv,'--test' in sys.argv)

