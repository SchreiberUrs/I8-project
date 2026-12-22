"""All labelled 3111 reads at one determined nonconstant longitudinal specialization."""
import B6_extended as ex
import B6_central3321 as central
import B6_fulltensor as sf
import B6_allsextic as bulk
import A0010_modcut as cut
from B6_native import enable
from B6_io import save as commit
from pathlib import Path
from hashlib import sha256
from time import process_time
import os,sys,json,numpy as np
W=Path(__file__).parent;K=(1,3,1,1);P=65537
def install():
    enable()
    ex.DOC=json.loads((W/'B6-3111-coherent.json').read_bytes());ex.K=K
    cut.alpha={3+j:3-k for j,k in enumerate(K)}
    ex.rows.cache_clear();bulk.evaluate=sf.evaluate
def run(flag,engine,jobs):
    install()
    dep=['B6-3111-coherent.json','B6_3111_lower.py','B6_extended.py','B6_fulltensor.py','B6_allsextic.py','A0010_allpull.py','A0010_modcut.py','A0010_modjet.py','A0010_flags.py','A0010_rank_batch.py','B6_native.py','B6-A-native.json']
    digest=sha256(b''.join((W/n).read_bytes() for n in dep)).hexdigest()
    path=W/f'B6-3111-{engine}-flag{flag}.json'
    doc=json.loads(path.read_bytes()) if path.exists() else dict(inputs=digest,flag=central.FLAGS[flag],prime=P,values={},summary={})
    assert doc['inputs']==digest
    def save():
        commit(path,doc)
    def lon(r,s):return sum(a*b for a,b in zip(r,s))
    vv=[[a*y-b*x for x,y in ((1,0),(0,1),(-1,-1))] for a,b in [central.FLAGS[flag][i] for i in (0,2,3)]]
    v=[lon(vv[i],vv[i])*lon(vv[(i+1)%3],vv[(i+2)%3])**2 for i in range(3)]
    assert len(set(v))>1;doc['standard_longitudinal']=[3*n-sum(v) for n in v]
    for j in jobs:
        if str(j) in doc['summary']:continue
        xs=[];ys=[]
        for th in ((0,1,2,3,4,5,6,7,-1,-2,-3) if j==3 else (1,2,3,4,5,6,7,-1,-2,-3)):
            ex.controls();direct=ex.af.shortlist(j,th,flag)
            if direct is None:continue
            a=[]
            for i in range(7):
                if i==j:continue
                ex.controls();key=f'{j}/{th}/{i}'
                if key not in doc['values']:
                    t=process_time();u=ex.evalone(j,i,th,flag,direct,engine)
                    doc['values'][key]=dict(v=u,dir=direct,cpu=round(process_time()-t,2));save()
                    print(key,u,flush=True)
                a.append(doc['values'][key]['v'])
            total=np.array(a).sum(axis=0)%P
            xs.append(th if j==3 else th**2);ys.append((total if j==3 else total*pow(th,-1,P)%P).tolist())
            if len(xs)==(5 if j==3 else 2):break
        if j==3:
            assert len(xs)==5
            for pow0 in (0,2,4):assert not np.any(np.array(ex.af.coefficient(xs,ys,pow0))),('forbidden angular parity',j,pow0)
        else:assert len(xs)==2
        k=4-K[j-3];u=k if j==3 else (k-1)//2
        doc['summary'][str(j)]=ex.af.coefficient(xs,ys,u);save();print('mark',j,doc['summary'][str(j)],flush=True)
if __name__=='__main__':run(int(sys.argv[1]),sys.argv[2],list(map(int,sys.argv[3:])) or [3,4,5,6])

