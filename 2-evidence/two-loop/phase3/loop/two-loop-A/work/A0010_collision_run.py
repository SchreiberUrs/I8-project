"""Compute the single-flag homogeneous 3210 functional and the full
epsilon^-1 residue. Targets along the separated D,B lines are regular
jets; the exceptional pair requires precisely one more derivative."""
from A0010_collision import *
from A0010_wallshift import interp
from A0010_resume import robust
from hashlib import sha256
def run(jobs):
    z0=check();src=[W/q for q in ('A0010_collision_run.py','A0010_collision.py','A0010_Qcompact.py','A0010_Qpruned.py','A0010_Qcontact.py','A0010_Qtest.py','A0010-3210-rational-rows.json')]
    sig=sha256(b''.join(p.read_bytes() for p in src)).hexdigest();p=W/'A0010-3210-collision-Q.json'
    z=json.loads(p.read_bytes()) if p.exists() else dict(source=sig,flag=BASE,normalization=-3920,values={},summary={})
    assert z['source']==sig
    def save():
        temp=p.with_suffix('.partial');temp.write_text(json.dumps(z,separators=(',',':')));robust(temp,p)
    for j in jobs:
        if str(j) in z['summary']:continue
        xs=[];ys=[];ps=[];k=4 if j==3 else j-3;parity=k%2
        for th,d in z0['common_angular_charts'][str(j)]:
            t=[Fr(0)]*9;res=t.copy()
            for i in range(7):
                if i==j:continue
                controls();key=f'{j}-{th}-{i}'
                if key not in z['values']:
                    L,B,r,pre,s,exceptional=geometry(j,i,th,d)
                    a,tm=state(j,i,L,B,r,pre,s,R.D)
                    rem,tm2=state(j,i,L,B,r,pre,s,(*R.D[:-1],0)) if exceptional else (['0']*9,[0,0])
                    z['values'][key]=dict(v=a,residue=rem,seconds=tm,extra_seconds=tm2,direction=d)
                    save();print(key,tm,tm2,flush=True)
                row=z['values'][key]
                t=[h+Fr(v) for h,v in zip(t,row['v'])];res=[h+Fr(v) for h,v in zip(res,row['residue'])]
            xs.append(th*th);ys.append([v/(th if parity else 1) for v in t]);ps.append([v/(th if parity else 1) for v in res])
        def proj(y):return [str(interp(xs,c,(k-parity)//2)) for c in zip(*y)]
        z['summary'][str(j)]=dict(regular=proj(ys),residue=proj(ps));save();print('mark',j,z['summary'][str(j)],flush=True)
    if len(z['summary'])==4:
        for n in ('regular','residue'):
            z[n]=[str(sum(map(Fr,c))) for c in zip(*[q[n] for q in z['summary'].values()])]
        assert not any(map(Fr,z['residue'][1:])),z['residue']
        assert all(Fr(v).numerator*pow(Fr(v).denominator,-1,65537)%65537==0 for v in z['regular'][1:]),z['regular']
        save()
    return z['summary']
if __name__=='__main__':run(list(map(int,sys.argv[1:])) or [3,6,5,4])

