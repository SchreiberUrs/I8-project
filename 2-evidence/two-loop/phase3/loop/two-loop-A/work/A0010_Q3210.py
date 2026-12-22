"""Rational 3210 flag projections using B's independent scaled integer
source tensor and A's own seven unprojected coherent tester channels."""
from A0010_flags import W,FLAGS,shortlist
from A0010_chart import install
from A0010_3210_transpose import unpack
from A0010_resume import robust
from A0010_wallshift import interp
from A0010_residual import flags
from A0006_benchmark import controls
from fractions import Fraction as Q
from time import perf_counter
from functools import cache
from hashlib import sha256
import numpy as np,json,sys
bw=W.parents[1]/'two-loop-B/work';sys.path.append(str(bw))
import B6_Q_dual_contacts as S
import B6_Q_pole as B
from flint import fmpq

@cache
def data():return json.loads((W/'A0010-3210-rational-rows.json').read_bytes())
@cache
def tester(r,name,b):
    if r:return None
    j=int(name[-1])
    if not j:
        if name.startswith('psi'):return None
        name='low'
    v=data()[name];s=v['sectors'][b]
    if not s:return None
    words=sorted({h for k,c in s for h in unpack(k)});ix={w:i for i,w in enumerate(words)}
    seq=[(tuple(ix[x] for x in sorted(unpack(k),key=lambda x:((x>>(2*j))&3)!=2)),c) for k,c in s]
    l=sorted({q[:2] for q,c in seq});rr=sorted({q[2:] for q,c in seq})
    li={q:i for i,q in enumerate(l)};ri={q:i for i,q in enumerate(rr)}
    C=np.zeros((len(l),len(rr)),dtype=object)
    for q,c in seq:C[li[q[:2]],ri[q[2:]]]+=c
    return words,[np.array(l).T,np.array(rr).T],C,v['denominator']
def init():
    install();B.probe=S.probe=tester;B.cut.alpha={3:3,4:0,5:1,6:2}
    u=json.loads((W/'A0010-twoflags.json').read_bytes())['regular_right']
    if len(FLAGS)==4:FLAGS.extend(u)
    assert FLAGS[4:]==u and S.FLAGS is FLAGS and B.FLAGS is FLAGS
def value(j,i,th,fi,d,pole):
    if pole:
        z=B.pick(j,i,th,fi,d,(3,4,5,6))[0];return [[sum(z)]]
    a=S.evaluate(j,i,th,fi,d)[0]
    return [[v[-1],*v[:-1]] for v in (a[1:] if j==3 else a)]
def mod(x):return int(x.p)*pow(int(x.q),-1,65537)%65537
def control(pole=False):
    fi=0;j=6;i=4;th=1
    p=W/('A0010-3210-GX-exchange-0.json' if pole else 'A0010-3210-all-lower-flag0.json')
    z=json.loads(p.read_bytes())['values'][f'{j}-{th}-{i}'];a=value(j,i,th,fi,z['direction'],pole)
    if pole:assert mod(a[0][0])==sum(z['values'])%65537,(a,z['values'])
    else:assert [[mod(v) for v in x] for x in a]==z['values'],(a,z['values'])
    return [[str(v) for v in x] for x in a]
def run(fi,pole=False,jobs=(3,6,5,4)):
    init();controls();group='poles' if pole else 'contacts'
    fn=W/f'A0010-3210-rational-{group}-{fi}.json'
    src=[W/'A0010_Q3210.py',W/'A0010-3210-rational-rows.json',W/'A0010-twoflags.json']
    src+=[bw/k for k in ('B6_Q_dual_contacts.py','B6_Q_project.py','B6_Q_volumes.py','B6_exact_six.py','B6_exact_pull.py','B6_ratjet.py','B6_Q_pole.py','B6_Q_order.py')]
    sig=sha256(b''.join(p.read_bytes() for p in src)).hexdigest()
    def save():
        x=fn.with_suffix('.partial');x.write_text(json.dumps(z,separators=(',',':')));robust(x,fn)
    z=json.loads(fn.read_bytes()) if fn.exists() else dict(source=sig,flag=FLAGS[fi],control=control(pole),values={},summary={})
    assert sig==z['source']
    for j in jobs:
        if str(j) in z['summary']:continue
        k=4 if j==3 else j-3;r=k%2;xs=[];ys=[]
        for th in range(r,9):
            controls();d=shortlist(j,th,fi)
            if d is None:continue
            vs=[]
            for i in range(7):
                if i==j:continue
                controls();key=f'{j}-{th}-{i}'
                if key not in z['values']:
                    st=perf_counter();a=value(j,i,th,fi,d,pole)
                    z['values'][key]=dict(values=[[str(v) for v in x] for x in a],direction=d,seconds=round(perf_counter()-st,2))
                    save();print(key,z['values'][key]['seconds'],flush=True)
                a=np.array([[Q(v) for v in x] for x in z['values'][key]['values']],dtype=object)
                vs.append(a.sum(axis=0))
            xs.append(th*th);ys.append(sum(vs)/(th if r else 1))
            if len(xs)==3-r:break
        assert len(xs)==3-r
        z['summary'][str(j)]=[str(interp(xs,v,(k-r)//2)) for v in zip(*ys)]
        save();print('projected',j,z['summary'][str(j)],flush=True)
    if len(z['summary'])==4:
        tt=[sum(map(Q,row)) for row in zip(*z['summary'].values())]
        if not pole:
            saved=json.loads((W/'A0010-residual.json').read_bytes())
            want=np.array(flags(FLAGS[fi]))@np.array(saved['coefficient_rows'])%65537
            assert [v.numerator*pow(v.denominator,-1,65537)%65537 for v in tt[1:]]==want[:-1].tolist()
        z['total']=list(map(str,tt));save()
    return z['summary']
if __name__=='__main__':run(int(sys.argv[1]),sys.argv[2]=='poles',list(map(int,sys.argv[3:])) or (3,6,5,4))

