"""Rational coherent-state maps on the two 3321 ordinary test functionals."""
from A0010_3210_normal import realmaps,trans,masks,layer,np,F,cache,Counter
from B6_ordinary_3321 import combine_chunks
from math import lcm,gcd,factorial
from functools import reduce
from pathlib import Path
import json
W=Path(__file__).parent
@cache
def local(n,kind):
    cs,cols,a,b,ds=layer(n);dim=len(cs)
    assert cols==masks(n)
    D=realmaps(n,kind) if n!=1 else np.eye(dim,dtype=object)
    re=a.T@D@a+b.T@D@b;im=a.T@D@b-b.T@D@a
    assert not np.any(im)
    deg=np.array(ds)[:,None]+np.array(ds)[None,:]
    assert not np.any((deg%2)*(re!=0))
    re=re*np.array([F(1,2**(int(v)//2)) for v in deg.flat],dtype=object).reshape(deg.shape)
    orig=cs;spin=3 if n%2 else 4;tar=7 if n%2 else 8
    k=0 if kind=='physical' else (tar-n)//2
    for j in range(k):
        nxt=layer(n+2*(j+1))[0];U=np.zeros((len(nxt),len(cs)),dtype=np.int64)
        for i,r in enumerate(cs):
            for f,v in enumerate(r):
                if v==1:
                    t=list(r);t[f]=2;U[nxt.index(tuple(t)),i]+=1
        re=U@re;cs=nxt
    re=re*F((-1)**k*factorial(spin-k),factorial(spin))
    den=lcm(*(F(v).denominator for v in re.flat))
    def code(c):return sum(x<<(2*f) for f,x in enumerate(c))
    return den,{code(q):[(code(cs[j]),int(re[j,i]*den)) for j in range(len(cs)) if re[j,i]] for i,q in enumerate(orig)}
def do(r,j,n,kind):
    if not r:return 1,{}
    dn,L=local(n,kind)
    assert sum(abs(v) for v in r.values())*max(sum(abs(c) for _,c in vs) for vs in L.values()) < 2**62
    ks=np.fromiter(r,dtype=np.int64);vs=np.fromiter(r.values(),dtype=np.int64)
    src=sum(((ks>>(8*f+2*j))&3)<<(2*f) for f in range(4));pc=np.array([i.bit_count() for i in range(256)])
    out=[]
    for q in np.unique(src):
        test=src==q;sub=ks[test];values=vs[test]
        for dest,coef in L[int(q)]:
            dif=q^dest
            mask,sg=trans(j,tuple(((dif>>(2*f))&3).bit_count()%2 for f in range(4)))
            delta=sum(((int(dif)>>(2*f))&3)<<(8*f+2*j) for f in range(4))
            a=sub&mask
            sign=1-2*((sg+sum(pc[(a>>(8*f))&255] for f in range(4)))&1)
            out.append((sub^delta,values*sign*coef))
    return dn,combine_chunks(out)
def sortrows(r):
    co=[Counter() for _ in range(5)]
    for k,v in r.items():
        words=sorted((k>>(8*f))&255 for f in range(4));deg={w.bit_count() for w in words}
        assert len(deg)==1,(k,words);b=deg.pop()-2;assert 0<=b<=4
        co[b][sum(x<<(8*f) for f,x in enumerate(words))]+=v
    return [{k:v for k,v in c.items() if v} for c in co]
def run():
    allrows=[];infos=[]
    for r in range(2):
        raw=[{int(k):int(v) for k,v in np.load(W/f'B6-3321-r{r}-c{j}.npy',allow_pickle=False)} for j in range(6)]
        dens={};cs={};info={}
        def put(key,a,den):
            cc=sortrows(a);d=reduce(gcd,(abs(v) for z in cc for v in z.values()),den)
            dens[key]=den//d;cs[key]=[{k:v//d for k,v in z.items()} for z in cc]
            info[key]=[len(z) for z in cs[key]]
        for c,(j,n,name) in enumerate([(0,1,'psi0'),(0,2,'lowgrav0'),(1,5,'psi1'),(2,5,'psi2'),(3,3,'psi3')]):
            den,a=do(raw[c],j,n,'raise');put(name,a,840*den)
        e=raw[-1];de=840
        for j,n in enumerate((6,6,4),1):
            den,a=do(e,j,n,'raise');put('grav'+str(j),a,de*den)
            d,e=do(e,j,n,'physical');de*=d
        assert not e
        allrows.append(dict(denominators=dens,channels=cs));infos.append(info)
    (W/'B6-3321-coherent.json').write_text(json.dumps(allrows,separators=(',',':'))+'\n')
    return infos
if __name__=='__main__':print(json.dumps(run(),indent=1))

