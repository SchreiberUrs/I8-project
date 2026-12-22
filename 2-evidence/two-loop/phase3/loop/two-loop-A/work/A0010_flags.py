"""A common angular deformation on every emitter of a coherent source read.
Compute the lower columns h0,h1 and two further compatible combinations
on a prescribed longitudinal flag. Every saved entry is replayable."""
from A0010_rank_batch import FLAGS,XI,DIRS
from A0010_allpull import *
from A0010_thin import make,mix
from A0010_modfast import fast
from A0006_benchmark import controls
from hashlib import sha256
from time import perf_counter
import sys,os

W=Path(__file__).resolve().parent
inputs=['A0010_flags.py','A0010_allpull.py','A0010_thin.py','A0010_modjet.py','A0010_modcut.py',
        'A0010_modstate.py','A0010_modfast.py','A0010_rank_batch.py','A0010_3210_transpose.py',
        'A0010-3210-sectors.json','A0010_native.py','A0010_jetring.ll']
def shortlist(j,th,n):
    # Unit pivots and moving-root slopes depend only on constant terms.
    saved=F.setring;F.setring=lambda sh:saved((0,)*len(sh))
    try:
        for direct in DIRS:
            ok=True
            for i in range(7):
                if j==i:continue
                try:
                    L,R,rf,pre,s=frame(j,i,4,th,XI,FLAGS[n],direct)
                    _,p=F.reduce(np.array([rf(k,int(k==2)) for k in range(3)],dtype=object),5)
                    if len(p)!=3:ok=False;break
                except (ValueError,StopIteration,ZeroDivisionError):ok=False;break
            if ok:return direct
        return None
    finally:F.setring=saved

def compute(j,i,th,n,direct,baseline):
    t0=perf_counter();L,R,rf,pre,s=frame(j,i,4,th,XI,FLAGS[n],direct)
    names=['low'] if j==3 else ['psi'+str(j-3),'grav'+str(j-3)]
    pulls=[pull_sectors(name,j,i,rf,s) for name in names]
    t1=perf_counter();forms=covariants(L,R);t2=perf_counter();H=make(forms);t3=perf_counter()
    H0=fast(forms) if baseline else None
    vals=[]
    for name,ws in zip(names,pulls):
        sp=3 if name.startswith('psi') else 4
        idx=F.coords.index((sp-2,*F.shape_[1:]))
        def projected(x):return (F.mul(x%P,F.const(pre).v)[idx]*pow(840,-1,P)%P).tolist()
        v=sum(F.mul(g,w[:,None,:]).sum(axis=-1)%P for g,w in zip(H,ws))
        vals.append((projected(F.mul(H0,ws[2][:,None,:]).sum(-1)) if baseline else [None,None])+projected(v))
    return vals,[round(t1-t0,3),round(t2-t1,3),round(t3-t2,3),round(perf_counter()-t3,3)]

def coefficient(xs,vs,k):
    out=np.zeros_like(np.array(vs[0],dtype=np.int64))
    for x,v in zip(xs,vs):
        p=[1];den=1
        for y in xs:
            if x==y:continue
            q=[0]*(len(p)+1)
            for i,c in enumerate(p):q[i]-=c*y;q[i+1]+=c
            p=q;den=den*(x-y)%P
        out=(out+np.array(v)*int(p[k]*pow(den,-1,P)%P))%P
    return out.tolist()

def run(flag,jobs):
    controls();native=W/'A0010_jetllvm.dll'
    if native.exists():
        from A0010_native import enable
        enable()
    digest=sha256(b''.join((W/p).read_bytes() for p in inputs)).hexdigest()
    fp=W/f'A0010-3210-extended-flag{flag}.json'
    z=json.loads(fp.read_bytes()) if fp.exists() else dict(prime=P,flag=FLAGS[flag],xi=XI,source=digest,
                  columns=['h0','h1',*mix],values={},summary={})
    assert z['source']==digest
    prev=W/f'A0010-3210-rank-flag{flag}.json'
    oz=json.loads(prev.read_bytes())['values'] if prev.exists() else {}
    def save():
        tmp=fp.with_suffix('.partial');tmp.write_text(json.dumps(z,separators=(',',':')));os.replace(tmp,fp)
    for j in jobs:
        if str(j) in z['summary']:continue
        hits=[]
        for th in (0,1,2,3,4,5,6,7,-1,-2,-3,9,10,11):
            controls();direct=shortlist(j,th,flag)
            if direct is None:continue
            vs=[]
            for i in range(7):
                if i==j:continue
                controls();key=f'{j}-{th}-{i}'
                if key not in z['values']:
                    old=oz.get(key,{}).get('values') if direct==DIRS[0] else None
                    rec,tim=compute(j,i,th,flag,direct,old is None)
                    if old is not None:
                        for a,b in zip(rec,old):a[:2]=b
                    z['values'][key]=dict(values=rec,times=tim,direction=direct)
                    save();print(key,rec,tim,flush=True)
                vs.append(z['values'][key]['values'])
            sums=(np.array(vs).sum(axis=0)%P).tolist();hits.append((th,sums))
            if len(hits)==5:break
        if len(hits)!=5:raise RuntimeError('insufficient common angular flags')
        xs,ys=zip(*hits);k=4 if j==3 else j-3
        if j!=3:assert coefficient(xs,ys,4)[0]==[0]*4,('cubic degree check',j,hits)
        z['summary'][str(j)]=coefficient(xs,ys,k);save()
        print('projected',j,z['summary'][str(j)],flush=True)
if __name__=='__main__':run(int(sys.argv[1]),list(map(int,sys.argv[2:])) or [3,6,5,4])

