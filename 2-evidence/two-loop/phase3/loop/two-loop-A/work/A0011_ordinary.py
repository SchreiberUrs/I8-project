"""All nine 3210 columns on an ordinary determining flag over Q.
The independent native integral engine evaluates the genuine physical
contact. A second rational toric engine retains each inner partition.
Published polynomial outer-wall correction is applied only at the end."""
from A0011_batch import init,pick,controls,W,FLAGS,shortlist
from A0010_Qinner import pick as exchanged
from A0010_collision_pole_sum import project
from A0010_residual import flags
from A0010_resume import robust
from replay_A0010 import digest
from fractions import Fraction as Q
from time import perf_counter
from contextlib import redirect_stdout
from io import StringIO
import sys,json
P=65537
def red(x):
    x=Q(str(x));return x.numerator*pow(x.denominator,-1,P)%P
def reference(fi,key):
    if fi==4:
        for n in ('A0010-3210-compact-Q-4.json','A0010-3210-rational-contacts-4.json'):
            p=W/n
            if not p.is_file():continue
            o=json.loads(p.read_bytes())['values'].get(key)
            if o:
                return o['v'] if 'v' in o else [str(sum(map(Q,v))) for v in zip(*o['values'])]
    if fi==0 and key=='6-1-4':
        return json.loads((W/'A0010-Qcompact-control.json').read_bytes())[1]['exact']
    return None
def main(fi,jobs):
    init();controls()
    bb=W.parents[1]/'two-loop-B/work'
    paths=[W/n for n in ['A0011_ordinary.py','A0011_batch.py','A0010_Qinner.py','A0010_Qtoric.py','A0010-3210-rational-rows.json','A0010_Q3210.py']]
    paths += [bb/n for n in ['B6_Q_one_contacts.py','B6_Q_orbit_project.py','B6_orbit_native.py','B6_orbit_native.dll','B6_simple_gauge.py','B6_Q_volumes.py']]
    sig={p.name:digest(p) for p in paths}
    fp=W/f'A0011-3210-ordinary-{fi}.json';z=json.loads(fp.read_bytes()) if fp.is_file() else dict(inputs=sig,flag=FLAGS[fi],values={},summary={})
    assert sig==z['inputs']
    def save():
        t=fp.with_suffix('.partial');t.write_text(json.dumps(z,separators=(',',':')));robust(t,fp)
    rm=json.loads((W/f'A0010-3210-all-lower-flag{fi}.json').read_bytes())['values'] if fi<4 else {}
    em=json.loads((W/f'A0010-3210-GX-exchange-{fi}.json').read_bytes())['values'] if fi<4 else {}
    for j in jobs:
        if str(j) in z['summary']:continue
        ks=4 if j==3 else j-3;par=ks%2;angles=0
        for th in range(par,9):
            d=shortlist(j,th,fi)
            if not d:continue
            for i in range(7):
                if i==j:continue
                controls();key=f'{j}-{th}-{i}'
                if key in z['values']:continue
                st=perf_counter();old=reference(fi,key)
                with redirect_stdout(StringIO()):c=old if old is not None else pick(j,th,i,fi,d)
                mid=perf_counter()
                e=[[str(v) for v in a] for a in exchanged(j,i,th,fi,d)]
                if rm:
                    assert list(map(red,c))==[sum(t)%P for t in zip(*rm[key]['values'])],(key,c)
                    assert [[red(x) for x in a] for a in e]==[[v[0] for v in a] for a in em[key]['parts']],key
                z['values'][key]=dict(contact=c,inner=e,direction=d,contact_imported=old is not None,
                                      seconds=[round(mid-st,2),round(perf_counter()-mid,2)])
                save();print(fi,key,z['values'][key]['seconds'],flush=True)
            angles+=1
            if angles==3-par:break
        assert angles==3-par
        def data(r):return list(map(Q,r['contact']))+[sum(sum(map(Q,c)) for c in r['inner'])]
        z['summary'][str(j)]=list(map(str,project(z['values'],j,10,data)));save()
    if len(z['summary'])==4:
        whole=[sum(map(Q,col)) for col in zip(*z['summary'].values())]
        wall=4284*flags(FLAGS[fi])[-1];gx=whole[0]+whole[-1]+wall;h=whole[1:-1]
        v=sum(c*a for c,a in zip(h,[0,12,2,8,0,-5,0,-8]))/504
        z['result']=dict(fixed=str(gx),homogeneous=list(map(str,h)),polynomial=str(whole[0]),
                         inner=str(whole[-1]),wall=str(wall),fill=str(v),residual=str(gx-v))
        save()
    return z.get('result',list(z['summary']))
if __name__=='__main__':print(main(int(sys.argv[1]),list(map(int,sys.argv[2:])) or [3,6,5,4]))
