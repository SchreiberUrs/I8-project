"""Angular conversion bounds on displayed four-form-strength presentations of the ordinary action."""
from B9_angular_ranks import *
def leading(m,h,c,f):
    return (2*m.cumsum(axis=1)<=np.cumsum([4*h+2*c+3*f,2*c+f,2*c+f,2*c+f,f])[None,:]).all(axis=1)
def main():
    sub=restrictions(20);big=ambient(20)
    ls=[l for l in sub if len(l)<=8];u=sorted(set().union(*(set(v) for v in sub.values())))
    U=np.asarray(u,dtype=np.int64);A=np.asarray([[sub[l].get(n,0) for n in u] for l in ls],dtype=np.int64)
    mu=[t+(0,)*(5-len(t)) for d in range(41) for t in parts(d,5,20)]
    hist=[(h,m-h-f,f) for m in range(2,11) for f in range(0,m+1,2) for h in range(m-f+1)]
    hi={};counts=Counter();ix={}
    for h,c,f in hist:
        m=h+c+f;d=20-f//2-c
        ix[m,d]=[i for i,l in enumerate(ls) if sum(l)==d and len(l)<=min(m-1,8 if m<10 else 5)]
    for j in range(0,len(mu),128):
        pack=np.asarray(mu[j:j+128],dtype=np.int64)
        b=branch(pack,U);t=trace(pack,U);buf={}
        for (m,d),I in ix.items():
            H=A[I,:]@((b+(-1)**d*t)//2).T
            R=H-np.asarray([[big[ls[a]].get(tuple(q),0) for q in pack] for a in I],dtype=np.int64)
            assert np.all(R>=0);buf[m,d]=R
        for h,c,f in hist:
            m=h+c+f;d=20-f//2-c
            js=np.flatnonzero(leading(pack,h,c,f))
            if not len(js): continue
            I=ix[m,d];part=buf[m,d][:,js];i,n=np.unravel_index(part.argmax(),part.shape)
            val=int(part[i,n])
            if val>hi.get((h,c,f),[-1])[0]:hi[h,c,f]=[val,ls[I[i]],mu[j+int(js[n])]]
            if m==10 and f==0 and h<=1:counts[h,c,f]+=int((part>0).sum())
    field=lambda k:','.join(map(str,k))
    by_ar={m:max(hi[k][0] for k in hist if sum(k)==m) for m in range(2,11)}
    out=W/'B9-flux-blocks.json'
    out.write_text(json.dumps(dict(max_rank=by_ar,content_bounds={field(k):v for k,v in hi.items()},
            top_nonzero_pairs={field(k):v for k,v in counts.items()},inputs={p.name:hashlib.sha256(p.read_bytes()).hexdigest()
            for p in (Path(__file__),W/'B9-angular-ranks.json',W/'B9_angular_ranks.py',
                      W.parents[1]/'two-loop-A/outbox/NOTE-A-0013-2.md')}),separators=(',',':'))+'\n',encoding='utf-8')
    print(by_ar,{field(k):hi[k] for k in counts},counts,hashlib.sha256(out.read_bytes()).hexdigest())
if __name__=='__main__':main()
