"""All ten rational 3210 exchanged propagators. On the analytic toric
lower ideal, factor each mass as a true monomial times a unit. Only the
unit is inverted, and only the Cauchy coefficients of the physical trace
can enter the result. All exterior state factors are over Q."""
from A0010_Qcompact import init,data,groups,controls,W,shortlist,FLAGS,unpack,robust
from A0010_flags import XI
from A0010_ordered import cumul
from A0010_wallshift import interp
import A0010_Qtoric as F
import A0010_modcut as cut
from functools import cache
from itertools import combinations
from fractions import Fraction as Fr
from math import prod
from time import perf_counter
import numpy as np,json,sys
def exterior(j,i,row,s,words):
    hc=np.array([row(k,int(k==2)) for k in range(3)],dtype=object)
    red,p=F.reduce(hc,5);assert len(p)==3
    fac=F.pol(F.det(hc[:,p]))*(-1)**sum(a-k for k,a in enumerate(p))
    keep=[k for k in range(9) if k not in p];ids={};rows=[]
    def insert(k,a,d):
        key=k,a,d
        if key not in ids:
            r=row(*key);q=(r-r[p]@red)[keep];ids[key]=len(rows);rows.append([F.pol(t) for t in q])
        return ids[key]
    seq={}
    for w in words:
        a=[]
        for k in range(3,7):
            m=w>>(2*(k-3))&3
            a.extend(insert(k,h,k in (i,j) and m==3) for h in (0,1) if m>>h&1)
        assert len(a)==4;seq[w]=tuple(a)
    det=F.termsdet(np.array(rows,dtype=object),F.ring)
    cols=[(0,1,2+x,2+y) for x,y in combinations(range(4),2)]
    ans={}
    for w,seq0 in seq.items():
        pref=fac
        if i>=3 and (w>>(2*(i-3))&3) in (0,3):pref=F.ring.mul(pref,F.pol(s))
        ans[w]=[F.ring.mul(pref,det(seq0,c)) for c in cols]
    return ans
def star(v):
    AB=list(combinations(range(4),2));o=[None]*6
    for k,ab in enumerate(AB):
        e=15;s=1
        for i in ab:
            j=(i+2)%4;s*=(-1)**((e%(1<<j)).bit_count())*(1 if i<2 else -1);e^=1<<j
        h=AB.index(tuple(i for i in range(4) if e>>i&1));o[h]=s*v[k]
    return o
def minimum(p):return tuple(map(int,map(min,zip(*p.monoms()))))
def quotientfactor(p,ds):
    if any(ds):return p//F.ctx.term(1,ds)
    return p
def term(X,v,weights,box,G,target):
    vs=[box.trim(x) for x in v]
    if not any(vs):return F.fmpq(0)
    @cache
    def y(w):
        return sum((box.mul(box.trim(x),a) for x,a in zip(X[w],vs) if x and a),F.zero)
    @cache
    def pair(q):return box.mul(y(q[0]),y(q[1]))
    total=F.zero
    for k,qs in weights.items():
        a=pair(k)
        if a:
            rhs=sum((c*pair(w) for w,c in qs),F.zero)
            if rhs:total+=box.mul(a,rhs)
    if not total:return F.fmpq(0)
    return box.mul(G,total)[target]
def pick(j,i,th,fi,d):
    old=cut.F,cut.alpha;cut.F=F;cut.alpha={3:3,4:0,5:1,6:2}
    try:L,R,row,pre,s=cut.frame(j,i,4,th,XI,FLAGS[fi],d)
    finally:cut.F,cut.alpha=old
    return prepared(L,R,row,pre,s,j,i)

def prepared(L,R,row,pre,s,j,i,extra=(),audit=None):
    names=['low'] if j==3 else ['psi'+str(j-3),'grav'+str(j-3)]
    weights=[groups(name,2,j) for name in names]
    words={w for g in weights for k,terms in g.items() for q in [k,*[a for a,c in terms]] for w in q}
    X=exterior(j,i,row,s,words);M=np.array([[F.pol(v) for v in r] for r in np.vstack((L,R))],dtype=object)
    det=F.termsdet(M,F.ring);AB=list(combinations(range(4),2))
    @cache
    def trip(t):
        ids=tuple(2*k+x for k in t for x in (0,1))
        return [det((0,1,2,3,4+a,4+b),ids) for a,b in AB]
    mass={(a,b):cut.mass(L[:,2*a:2*a+2],L[:,2*b:2*b+2]) for a,b in combinations(range(6),2)}
    out=[[] for _ in names];caps=F.ring.caps
    for index,A in enumerate(list(combinations(range(6),3))[:10]):
        B=tuple(k for k in range(6) if k not in A)
        a,b=[[mass[k] for k in combinations(t,2)] for t in (A,B)]
        m=sum(a);assert m==sum(b)
        dif=minimum(F.pol(m))
        unit=quotientfactor(F.pol(m),dif);unit0=unit[(0,)*len(caps)];assert unit0
        if audit is not None:
            q,c0=audit[index]
            assert tuple(dif[:4])==tuple(q) and unit0==int(c0) and not any(dif[4:])
        src=sum(2*prod(v)-m*sum(x*y for x,y in combinations(v,2)) for v in (a,b))
        pref=F.pol(-pre*src/4)
        for ind,(name,ww) in enumerate(zip(names,weights)):
            tar=(*cumul((1 if name.startswith('psi') else 2,*F.box[1:])),*extra)
            tgt=tuple(x+y for x,y in zip(tar,dif))
            assert all(x+y<=z for x,y,z in zip(tgt,dif,caps))
            B0=F.Box(tgt);f=B0.trim(pref)
            if not f:out[ind].append(F.fmpq(0));continue
            lo=minimum(f);tgt=tuple(x-y for x,y in zip(tgt,lo));box=F.Box(tgt)
            G=box.mul(quotientfactor(f,lo),box.inv(box.trim(unit)))
            val=F.fmpq(0)
            for side in (A,B):
                v=trip(side)
                val+=term(X,v,ww,box,G,tgt)+term(X,star(v),ww,box,G,tgt)
            out[ind].append(val/data()[name]['denominator'])
    return out
def run(fi,pilot=False,jobs=(3,6,5,4)):
    from hashlib import sha256
    init();controls();files=['A0010_Qinner.py','A0010_Qtoric.py','A0010-3210-rational-rows.json','A0010_Qcompact.py']
    sig=sha256(b''.join((W/n).read_bytes() for n in files)).hexdigest();fp=W/f'A0010-3210-toric-Q-{fi}.json'
    z=json.loads(fp.read_bytes()) if fp.exists() else dict(source=sig,flag=FLAGS[fi],values={},summary={})
    assert z['source']==sig
    ref=json.loads((W/f'A0010-3210-GX-exchange-{fi}.json').read_bytes()) if fi<4 else None
    def save():
        t=fp.with_suffix('.partial');t.write_text(json.dumps(z,separators=(',',':')));robust(t,fp)
    for j in ([6] if pilot else jobs):
        r=(4 if j==3 else j-3)%2;xs=[];ys=[]
        for th in range(r,9):
            d=shortlist(j,th,fi)
            if d is None:continue
            s=Fr(0)
            for i in ([4] if pilot else range(7)):
                if i==j:continue
                controls();key=f'{j}-{th}-{i}'
                if key not in z['values']:
                    st=perf_counter();oo=pick(j,i,th,fi,d)
                    a=[[str(v) for v in row] for row in oo];v=sum(map(sum,oo))
                    if ref:
                        check=[[int(h.p)*pow(int(h.q),-1,65537)%65537 for h in row] for row in oo]
                        assert check==[[v[0] for v in row] for row in ref['values'][key]['parts']],(key,check,ref['values'][key]['parts'])
                    z['values'][key]=dict(parts=a,v=str(v),seconds=round(perf_counter()-st,2));save();print(key,z['values'][key]['seconds'],flush=True)
                if pilot:return z['values'][key]
                s+=Fr(z['values'][key]['v'])
            xs.append(th**2);ys.append(s/(th if r else 1))
            if len(xs)==3-r:break
        k=4 if j==3 else j-3;z['summary'][str(j)]=str(interp(xs,ys,(k-r)//2));save()
    if len(z['summary'])==4:z['total']=str(sum(map(Fr,z['summary'].values())));save()
    return z['summary']
if __name__=='__main__':print(run(int(sys.argv[1]),'--pilot' in sys.argv))

