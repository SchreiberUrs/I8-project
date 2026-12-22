"""Coefficient and possible simple pole of the genuine ten six-wave
exchanges on B=D, C(A,D,D)=0. The monomial part of each physical mass
is controlled before the epsilon specialization."""
from A0010_Qinner import prepared,star,F,controls,W,robust,XI
from A0010_collision import BASE,DELTA,ns,numerator_frame,check
from A0010_wallshift import interp
from A0010_ordered import cumul
from flint import fmpq_mpoly_ctx
from fractions import Fraction as Fr
from hashlib import sha256
from time import perf_counter
import json,sys

def geometry(j,i,th,d):
    ex={j,i}=={3,6};alpha={3:3,4:0,5:1,6:2};order=int(ex)
    orig=(2,)+tuple(alpha[k]+3*int(i==k) for k in range(3,7) if k!=j)
    F.ctx=fmpq_mpoly_ctx.get(('z0','z1','z2','z3','eps'))
    F.G=F.ctx.gens();F.zero=F.ctx.constant(0);F.one=F.ctx.constant(1)
    def set_(shape):
        assert tuple(shape)==orig
        F.box=tuple(shape);F.ring=F.Box(tuple(x+y for x,y in zip(cumul(shape),(0,0,2,4)))+(order,))
    def var_(i):
        return F.Q(F.ring.trim(F.ctx.term(1,tuple(int(k>=i) for k in range(4))+(0,))))
    # Keep the ordinary toric constructor unchanged for other code.
    class Chart:pass
    C=Chart()
    for key in ('h','const','solve3','dar'):setattr(C,key,getattr(F,key))
    C.setring=set_;C.var=var_;set_(orig);eps=F.Q(F.ring.trim(F.G[-1]));rs=list(BASE)
    rs[-1]=tuple(q+eps*v for q,v in zip(BASE[-1],DELTA))
    ns.update(F=C,alpha=alpha);L,B,r,p,s,m=numerator_frame(j,i,4,th,XI,rs,d)
    if ex:
        a=F.pol(m);v=a[(0,0,0,0,1)];assert a==v*F.G[-1] and v
        p=p/v
    else:
        assert F.h(m);p=p/F.const(m)
    return L,B,r,p,s,ex

def one(j,i,th,d):
    audit=json.loads((W/'A0010-collision-units.json').read_bytes())['units'][f'{j}-{i}']
    L,B,r,p,s,ex=geometry(j,i,th,d)
    a=prepared(L,B,r,p,s,j,i,(int(ex),),audit)
    rem=prepared(L,B,r,p,s,j,i,(0,),audit) if ex else [[F.fmpq(0)]*10 for q in a]
    return dict(parts=[[str(v) for v in row] for row in a],total=str(sum(map(sum,a))),residue=str(sum(map(sum,rem))))
def run(jobs):
    controls();setup=check();src=['A0010_collision_inner.py','A0010_collision.py','A0010_Qinner.py','A0010_Qtoric.py','A0010-collision-units.json','A0010-3210-rational-rows.json']
    sig=sha256(b''.join((W/n).read_bytes() for n in src)).hexdigest();f=W/'A0010-3210-collision-poles-Q.json'
    z=json.loads(f.read_bytes()) if f.exists() else dict(source=sig,flag=BASE,values={},summary={});assert sig==z['source']
    def save():
        t=f.with_suffix('.partial');t.write_text(json.dumps(z,separators=(',',':')));robust(t,f)
    for j in jobs:
        if str(j) in z['summary']:continue
        k=4 if j==3 else j-3;r=k%2;xs=[];ys=[];rr=[]
        for th,d in setup['common_angular_charts'][str(j)]:
            vs=[];rs=[]
            for i in range(7):
                if i==j:continue
                controls();key=f'{j}-{th}-{i}'
                if key not in z['values']:
                    st=perf_counter();row=one(j,i,th,d);row['seconds']=round(perf_counter()-st,2);z['values'][key]=row;save()
                    print(key,row['seconds'],flush=True)
                vs.append(Fr(z['values'][key]['total']));rs.append(Fr(z['values'][key]['residue']))
            xs.append(th**2);ys.append(sum(vs)/(th if r else 1));rr.append(sum(rs)/(th if r else 1))
        z['summary'][str(j)]=dict(finite=str(interp(xs,ys,(k-r)//2)),residue=str(interp(xs,rr,(k-r)//2)));save()
        print('mark',j,z['summary'][str(j)],flush=True)
    if len(z['summary'])==4:
        for n in ('finite','residue'):z[n]=str(sum(Fr(v[n]) for v in z['summary'].values()))
        save()
    return z['summary']
if __name__=='__main__':print(run(list(map(int,sys.argv[1:])) or [3,6,5,4]))

