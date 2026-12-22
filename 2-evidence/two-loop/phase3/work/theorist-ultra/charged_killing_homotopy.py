"""Free-fiber closure of the two background Killing spinors in the charged recoil chart."""
from charged_bosonic_perturbiner import *
from hashlib import sha256

def spinor_old(mask):
    return {j:1/alpha for j in range(32) for m,alpha in hc.Jspin(j).items() if m==mask}

def screen_spin(k,D):
    n=hc.screen(k)
    sig=clean({m:sum(n[i]*D.get((i,m),0) for i in range(5)) for m in range(32)})
    return sums((1,D),(-1,{(i,m):a*b for i,a in enumerate(k) if a for m,b in sig.items()}))

def project(k,parity,d):
    if parity:return screen_spin(k,d)
    h,c=physical(k,*d)
    return {(t,a):x for t,f in enumerate((h,c)) for a,x in f.items()}

def samples():
    for path,digest in hc.PINS.items():assert sha256(path.read_bytes()).hexdigest()==digest
    data=hc.HERE/'clebsch-regular-detector.json'
    assert sha256(data.read_bytes()).hexdigest()=='da3cd93d9842a8134cb48a281bca176f28fa7501668e6f605aaae2ffcaa7776e'
    d=json.loads(data.read_text());rho=d['charged_recoil']['covector']
    B={1<<(5+i)|1<<9:Q(x,2) for i,x in enumerate(rho) if x}
    ep=sums((1,{0:Q(1)}),(-1,G['slash'](B,{0:Q(1)})))
    eta=spinor_old(1)
    assert not G['slash'](B,eta)
    stats=Counter();parts=Counter()
    for row in (0,34,124,213):
        for h,C in fields(d,row):
            F=wedge(h+(0,)*6,C)
            for m in (0,1,2,4,8,16):assert not fluxT(F,spinor_old(m))
    for o,axis in product(range(2),range(4)):
        z=hc.exceptional(o,axis)
        for kidx,(parity,d0) in z.items():
            k=hc.geom()[kidx];p=vec(k)
            d=oldspin(d0) if parity else ({},d0)
            x=project(k,parity,d);u,v=[G['charge'](p,a,(parity,d)) for a in (ep,eta)]
            if parity:
                h,c=physical(k,*v[1])
                assert not h and all(all(j>=5 and j<=9 for j in range(11) if m>>j&1) for m in c)
                parts[o,len(c)>0]+=1
            images=[]
            for a,b in ((ep,v),(eta,u),(ep,u),(eta,v)):
                par,di=G['charge'](p,a,b);assert par==parity;images.append(project(k,par,di))
            uv=sums((1,images[0]),(1,images[1]));term=next(iter(x));mu=uv.get(term,0)/x[term]
            assert mu and not sums((1,uv),(-mu,x)) and not images[2] and not images[3],(o,axis,kidx,mu)
            stats[kidx,parity,mu]+=1
    print('old eta',eta,'anti-commutator by charged leg/parity/constant',stats,'bare bottom form columns by orientation/nonzero',parts)
if __name__=='__main__':samples()

