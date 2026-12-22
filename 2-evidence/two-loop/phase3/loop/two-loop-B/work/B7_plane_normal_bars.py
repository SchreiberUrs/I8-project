"""One transverse Bockstein at Cartan-pure rank-two ghosts and diagonal normal cohomology."""
from B7_bose_orbital_rows import *
from itertools import combinations
from B7_four_intrinsic_census import single
@cache
def bars(k,w):
    a=3+w-k;rows=single(k,a);free=[];remaining=Counter()
    for kind,t,wt,n in rows:
        reg=(kind in ('X','Y') or k==0 and kind=='F' or kind=='B' and (k,w,t,wt) in ((2,0,2,(0,0,-2)),(3,0,2,(2,0,-2))))
        if reg:free.append((kind,t,wt,n,0))
        else:remaining[t,wt]+=n
    out=list(free)
    for (t,wt),n in sorted(remaining.items()):
        d=remaining[t,wt]
        if not d:continue
        nxt=(t+1,tuple(i+1 for i in wt))
        assert d>0 and remaining[nxt]>=d,(k,w,t,wt,remaining)
        remaining[nxt]-=d;remaining[t,wt]=0;out.append(('T',t,wt,d,1))
    assert not any(remaining.values());return tuple(out)
@cache
def exterior_standard(ks):
    if not ks:return (1,)
    b=[1]
    for k in ks:
        a=b+[0]*k
        for i,x in enumerate(b):a[i+k]-=(-1)**k*x
        b=a
    z=[]
    for a in b:z.append(a-(z[-1] if z else 0))
    assert z[-1]==0
    return tuple(z[:-1])
def hardphase(types,slots):
    r=sum(3+w-k for k,w in types)
    L=2*sum(k for k,w in types)//3-1-sum(w for k,w in types)
    v=0
    for order,num,sg in ((1,1,1),(2,3,-1),(3,2,1)):
        p=sg**(L+1)
        for k,w,j in slots:
            a=3+w-k;tr=2 if j%order==0 else 0 if order==2 else -1
            u,x=1,tr
            for _ in range(a):u,x=x,tr*x-(sg**j)*u
            p*=u
        v+=num*p
    assert v%6==0
    return v//6
@cache
def analyse(types,h,mode):
    # labelled means every slot kept independent; full dresses with anchor and longitudinal Bose.
    if mode=='full':by=Counter(types);gs=list(by.items())
    else:gs=[(kw,1) for kw in types]
    fac=prod(factorial(n) for kw,n in gs);res=Counter();raw=Counter()
    top=20+2*sum(w for k,w in types)-2*sum(k for k,w in types)//3+h-1
    for cyc in product(*(cys(m) for kw,m in gs)):
        slots=tuple((*kw,j) for (kw,m),c in zip(gs,cyc) for j in c);bose=hardphase(types,slots) if mode=='full' else 1
        orbitweight=bose*fac//prod(nzcyc(c) for c in cyc)
        if not orbitweight:continue
        for word in product(*(bars(k,w) for k,w,j in slots)):
            bt=sum(j*t for (k,w,j),(kind,t,wt,n,bar) in zip(slots,word));x=sum(j for (k,w,j),(kind,t,wt,n,bar) in zip(slots,word) if kind=='X');y=sum(j for (k,w,j),(kind,t,wt,n,bar) in zip(slots,word) if kind=='Y')
            ids=tuple(sorted(j for (k,w,j),(kind,t,wt,n,bar) in zip(slots,word) if bar))
            cs=tuple(sorted((wt,j) for (k,w,j),(kind,t,wt,n,bar) in zip(slots,word)))
            sg=(-1)**sum((j-1)*t for (k,w,j),(kind,t,wt,n,bar) in zip(slots,word))
            coeff=orbitweight*sg*prod(n for kind,t,wt,n,bar in word)
            for p,mul in enumerate(exterior_standard(ids)):
                if not mul:continue
                i=top-bt-p
                if not 0<=i<=6:continue
                for ii,de,mu in bott_table():
                    if ii!=i:continue
                    b3=de+x+2*y-9-3*(h-1)
                    if b3<0 or b3%3 or b3 and ids:continue
                    b=b3//3;tw=h-i+1+2*b+p
                    req=tuple(a-z-tw for a,z in zip(mu,(5,3,1)))
                    val=highest(cs,(),0,req)
                    if val:res[i,b]+=coeff*mul*val
    assert all(v%fac==0 and v>=0 for v in res.values()),(types,h,mode,res)
    return {(i,b):v//fac for (i,b),v in res.items() if v}
def main():
    src=R/'B7-bose-orbital-rows.json';base=json.loads(src.read_bytes());out=[]
    for row in base['rows']:
        if not row['bose']:continue
        ty=tuple(zip(row['k'],row['w']));mode='full' if len(row['remaining'])==4 else 'labelled'
        v=[analyse(ty,h,mode) for h in (0,1,2)];ds=[sum(q.values()) for q in v]
        out.append(dict(k=row['k'],w=row['w'],mode=mode,dimensions=ds,lower=max(0,ds[1]-ds[0]-ds[2]),old=row['bose'],rows=[[(i,b,n) for (i,b),n in sorted(q.items())] for q in v]))
    p=R/'B7-plane-normal-bars.json';p.write_text(json.dumps(dict(rows=out,inputs={q.name:sha256(q.read_bytes()).hexdigest() for q in (Path(__file__),src,R/'B7_four_intrinsic_census.py')}),separators=(',',':'))+'\n')
    print('current cases',len(out),'raw normal nonzero',sum(r['dimensions'][1]>0 for r in out),'improved',sum(r['dimensions'][1]<r['old'] for r in out),'positive lower',sum(bool(r['lower']) for r in out),flush=True)
    print('four',[(r['k'],r['dimensions'],r['lower']) for r in out if r['mode']=='full'],sha256(p.read_bytes()).hexdigest())
if __name__=='__main__':main()
