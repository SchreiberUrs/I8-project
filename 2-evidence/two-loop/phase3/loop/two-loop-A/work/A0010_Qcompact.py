"""Direct rational 3210 regular polynomial projection. Coalesce the
quartic tester by left/right pairs before the geometric multiplication,
strip common Taylor powers, and evaluate each Bose orbit only once."""
from A0010_Qcontact import Ring,R,frame,controls,W,shortlist,cf,harmonic
from A0010_Qpruned import evalcut
from A0010_Qtest import minors
from A0010_3210_transpose import unpack
from A0010_chart import install
from A0010_flags import FLAGS
from A0010_resume import robust
from A0010_wallshift import interp
from A0010_residual import flags
from flint import fmpq
from collections import Counter,defaultdict
from functools import cache
from math import factorial,prod
from fractions import Fraction as Q
from itertools import combinations_with_replacement
from hashlib import sha256
from time import perf_counter
import json,sys
class Subring(Ring):
    def convert(self,v):
        if not isinstance(v,R.Q):return super().convert(v)
        return self.ctx.from_dict({tuple(c[i] for i in self.active)+(0,)*6:fmpq(x) for c,x in zip(R.coords(R.D),v.v)
                                  if x and all(a<=b for a,b in zip(c,self.shape))})
@cache
def data():return json.loads((W/'A0010-3210-rational-rows.json').read_bytes())
def init():
    install();u=json.loads((W/'A0010-twoflags.json').read_bytes())['regular_right']
    if len(FLAGS)==4:FLAGS.extend(u)
@cache
def groups(name,b,j):
    s=data()[name]['sectors'][b];g=defaultdict(list)
    for key,n in s:
        w=sorted(unpack(key),key=lambda x:((x>>(2*(j-3)))&3)!=2)
        g[tuple(w[:2])].append((tuple(w[2:]),n))
    return g
def transpose(K,j,i,r,s,pre):
    names=['low'] if j==3 else ['psi'+str(j-3),'grav'+str(j-3)]
    tests=[Counter() for _ in range(3)]
    for b in range(5):
        info=[groups(n,b,j) for n in names];words=set()
        for gr in info:
            for pair,vs in gr.items():
                words.update(pair)
                for rs,m in vs:words.update(rs)
        if not words:continue
        X=minors(K,j,i,r,s,words,b)
        @cache
        def pair(ww):return K.mul(X[ww[0]],X[ww[1]])
        for name,gr in zip(names,info):
            cap=list(K.caps)
            if name.startswith('psi'):cap[0]=1
            raw=K.zero
            for k,v in gr.items():
                l=pair(k)
                if l:
                    right=sum((n*pair(a) for a,n in v),K.zero)
                    raw+=K.mul(l,right)
            if not raw:continue
            pol=K.mul(raw,K.convert(pre))/data()[name]['denominator']
            for e,v in pol.terms():
                coords=e[:K.n];sp=e[K.n:]
                if any(h>x for h,x in zip(coords,cap)):continue
                w=tuple(a for a,t in enumerate(sp) for _ in range(t))
                mult=factorial(4)//prod(factorial(t) for t in sp)
                rev=tuple(x-h for x,h in zip(cap,coords))
                tests[min(b,4-b)][(rev,w)]+=v/mult
    ans=[]
    for b,tab in enumerate(tests):
        if b==2 and tab:
            d=defaultdict(dict)
            for (ix,w),v in tab.items():d[w][ix]=v
            out=Counter()
            for w in combinations_with_replacement(range(6),4):
                for a,v in harmonic(w).items():
                    for ix,c in d.get(a,{}).items():out[ix,w]+=cf(v)*c
            tab=out
        ans.append({(ix+tuple(w.count(a) for a in range(6))):v for (ix,w),v in tab.items() if v})
    return ans
def one(j,i,th,fi,d):
    L,B,rf,pre,s=frame(j,i,4,th,fi,d,{3:3,4:0,5:1,6:2})
    K=Ring(R.D);t=perf_counter();tests=transpose(K,j,i,rf,s,pre);t1=perf_counter()
    ex=[(k,v) for tab in tests for k,v in tab.items()]
    if not ex:return ['0']*9,[round(t1-t,2),0],(0,)*4
    box=[0]*4
    for a,i0 in enumerate(K.active):box[i0]=int(max(k[a] for k,v in ex))
    U=Subring(box);keep=[K.active.index(q) for q in U.active]
    ts=[{tuple(k[a] for a in keep)+k[K.n:]:v for k,v in tab.items()} for tab in tests]
    vals,_=evalcut(U,L,B,ts)
    return list(map(str,vals)),[round(t1-t,2),round(perf_counter()-t1,2)],box
def main(fi,pilot=False):
    init();controls();ref=W/'A0010-3210-rational-rows.json'
    sig=sha256(b''.join((W/(q+'.py')).read_bytes() for q in ('A0010_Qcompact','A0010_Qgeom','A0010_Qtest','A0010_Qcontact','A0010_Qpruned'))+ref.read_bytes()).hexdigest()
    p=W/f'A0010-3210-compact-Q-{fi}.json'
    z=json.loads(p.read_bytes()) if p.exists() else dict(source=sig,flag=FLAGS[fi],values={},summary={})
    assert sig==z['source']
    old=json.loads((W/f'A0010-3210-all-lower-flag{fi}.json').read_bytes()) if fi<4 else None
    def save():
        temp=p.with_suffix('.partial');temp.write_text(json.dumps(z,separators=(',',':')));robust(temp,p)
    check=json.loads((W/'A0010-Qcompact-control.json').read_bytes())
    priorfile=W/f'A0010-3210-rational-contacts-{fi}.json'
    prior=json.loads(priorfile.read_bytes())['values'] if priorfile.exists() else {}
    for j in ([6] if pilot else [3,6,5,4]):
        k=4 if j==3 else j-3;r=k%2;xs=[];ys=[]
        for th in range(r,9):
            d=shortlist(j,th,fi)
            if not d:continue
            vv=[]
            for i in ([4] if pilot else range(7)):
                if i==j:continue
                controls();key=f'{j}-{th}-{i}'
                if key not in z['values']:
                    v,tm,box=one(j,i,th,fi,d)
                    if key in prior:
                        assert list(map(Q,v))==[sum(map(Q,c)) for c in zip(*prior[key]['values'])]
                    for record in check:
                        if record['flag']==fi and record['key']==[j,th,i]:
                            assert v==record['exact']
                    if old:
                        mod=[Q(a).numerator*pow(Q(a).denominator,-1,65537)%65537 for a in v]
                        q=old['values'][key]['values'];assert mod==[sum(t)%65537 for t in zip(*q)],(key,mod,q)
                    z['values'][key]=dict(v=v,seconds=tm,cap=box,direction=d);save()
                    print(key,tm,box,flush=True)
                if pilot:return z['values'][key]
                vv.append(list(map(Q,z['values'][key]['v'])))
            xs.append(th**2);ys.append([sum(c)/(th if r else 1) for c in zip(*vv)])
            if len(xs)==3-r:break
        v=[interp(xs,y,(k-r)//2) for y in zip(*ys)];z['summary'][str(j)]=list(map(str,v));save()
    cols=[sum(map(Q,v)) for v in zip(*z['summary'].values())]
    z['total']=list(map(str,cols));save();return z['total']
if __name__=='__main__':print(main(int(sys.argv[1]),'--pilot' in sys.argv))

