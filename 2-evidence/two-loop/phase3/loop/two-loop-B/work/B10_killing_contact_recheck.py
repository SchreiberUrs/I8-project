"""Direct full external tensors at finite primes and independent exact-design Haar weights for the protected-locus test."""
from fractions import Fraction as Q
from functools import cache
from hashlib import sha256
from itertools import combinations,permutations,product
from pathlib import Path
from time import perf_counter
import json
import numpy as np
import B10_adapted_contact as b
W=b.W
def cov(a,c,p):
    out={}
    for u,s in a.items():
        for v,t in c.items():
            if u&v:continue
            k=u|v
            phase=(-1)**sum((v%bit).bit_count() for bit in (1<<x for x in range(11) if u>>x&1))
            out[k]=(out.get(k,0)+phase*s*t)%p
    return {k:v for k,v in out.items() if v}
def match(labels):
    if not labels:
        yield ()
        return
    a=labels[0]
    for j,v in enumerate(labels[1:],1):
        for rem in match(labels[1:j]+labels[j+1:]):
            yield ((a,v),)+rem
def polar(p,x,y):
    b.P=p;mom,n,e,test,Fs,ev=b.data()
    s=list(n);s[4]=1
    axis=tuple((x*k+y*l)%p for k,l in zip(s,n))
    H=[[b.interior(axis,F) for F in col] for col in Fs]
    tensor={}
    for i,j in combinations(range(10),2):
        diff=tuple((t-u)%p for t,u in zip(mom[i],mom[j]))
        tensor[i,j]=[[b.interior(diff,cov(A,B,p)) for B in H[j]] for A in H[i]]
    marks,idx,sg=b.signs(4);dual={a:(marks[i],int(z)) for a,i,z in zip(marks,idx,sg)}
    def obs(i,j,t):
        return ((ev[i]@t%p)*ev[j]).sum(axis=1)%p
    def operators(i,j,q):
        D={}
        for a,line in enumerate(tensor[i,j]):
            for d,f in enumerate(line):
                for key,v in b.interior(q,f).items():
                    if key not in D:D[key]=np.zeros((len(tensor[i,j]),len(line)),dtype=np.int64)
                    D[key][a,d]=v
        Z={}
        for k,V in D.items():
            t=obs(i,j,V)
            if t.any():Z[k]=t
        return Z
    out=np.zeros(len(test),dtype=np.int64);ops=0
    g=[b.dense(g,4) for g in Fs];anchors={k:obs(*k,b.pair(g[k[0]],g[k[1]],4)) for k in tensor}
    for a,q in enumerate(mom):
        Z={v:operators(*v,q) for v in tensor if a not in v}
        @cache
        def edge(e,f):
            s=0
            for k,v in Z[e].items():
                d,phase=dual[k]
                if d in Z[f]:s+=phase*v*Z[f][d]
            return s%p
        for h in range(10):
            w=b.dot(q,mom[h])
            if a==h or not w:continue
            t=anchors[tuple(sorted((a,h)))]*w%p
            if not t.any():continue
            labs=tuple(i for i in range(10) if i not in (a,h))
            V=0
            for e,f,g1,g2 in match(labs):
                V+=edge(e,f)*edge(g1,g2)+edge(e,g1)*edge(f,g2)+edge(e,g2)*edge(f,g1)
                ops+=1
            out=(out+t*(V%p))%p
    out=out*pow(16,-1,p)%p
    return int(test@out)%p,sha256(('\n'.join(map(str,out))+'\n').encode()).hexdigest(),ops
def mod(q,p):return q.numerator*pow(q.denominator,-1,p)%p
def haar_orbits(p,sqrtm,call):
    dirs=[((0,0,1),Q(1,21)),((0,1,1),Q(32,945)),((1,1,1),Q(9,35)),((0,1,2),Q(125,189))]
    S=0
    for d,weight in dirs:
        norm=sum(z*z for z in d);site=set()
        for a,b,c in permutations(d):
            for s,t,u in product((-1,1),repeat=3):site.add((s*a,t*b,u*c))
        acc=0
        for x,y,z in sorted(site):
            a=x%p;b=y*sqrtm%p
            if a or b:acc+=pow(b,8,p)*call(a*pow(b,-1,p)%p,1) if b else pow(a,8,p)*call(1,0)
        S+=mod(weight/Q(len(site)*norm**4),p)*(acc%p)
    # In two dimensions the input true symmetric eighth metric equals 384/105
    # times the average over the unit circle; rotating the circle makes its unit
    # vector uniform on the ordinary two-sphere.
    return S*mod(Q(384,105),p)%p
def main():
    tick=perf_counter();p0=W/'B10-killing-contact.json';p1=W/'B10-killing-haar.json'
    prior=json.loads(p0.read_bytes())['results'][0];H=json.loads(p1.read_bytes());data={}
    for p in (1009,1013,65537):
        raw,dig,ops=polar(p,0,1)
        assert raw==prior['residues'][str(p)] and dig==prior['reduced_value_digests'][str(p)]
        seen={(0,1):raw}
        def lookup(a,b):
            if (a,b) not in seen:seen[a,b]=polar(p,a,b)[0]
            return seen[a,b]
        im=next(j for j in range(1,p) if j*j%p==p-1)
        mean=haar_orbits(p,im,lookup)
        assert mean==H['residues'][str(p)][2],(p,mean,H['residues'][str(p)])
        data[str(p)]=dict(original=raw,all_products_sha256=dig,matchings=ops,independent_rotated_samples=len(seen),Haar=mean)
        print(p,data[str(p)],round(perf_counter()-tick,2),flush=True)
    dst=W/'B10-killing-contact-recheck.json';src=(Path(__file__),p0,p1,W/'B10_adapted_contact.py',b.PACK,b.SEP,b.D2)
    dst.write_text(json.dumps(dict(results=data,inputs={t.name:sha256(t.read_bytes()).hexdigest() for t in src}),indent=2)+'\n',encoding='utf-8')
    print(sha256(dst.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':
    main()

