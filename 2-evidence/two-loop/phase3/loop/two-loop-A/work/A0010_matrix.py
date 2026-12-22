"""Complete 3210 homogeneous sextic matrix in the four independent flags.
The angular sample count uses four-dimensional helicity parity. The
additional polynomial GX column excludes its rational exchange terms."""
from A0010_totalcontact import *
from A0010_flags import coefficient,shortlist
from A0010_resume import robust
from time import perf_counter
from hashlib import sha256
import sys
files=['A0010_matrix.py','A0010_boseplan.py','A0010_volumes.py','A0010_totalcontact.py','A0010_dualblocks.py',
       'A0010_allpull.py','A0010_thin.py','A0010_modjet.py','A0010_modcut.py','A0010_modstate.py',
       'A0010_flags.py','A0010_jetring.ll','A0010_native.py','A0010-3210-sectors.json']
def run(fi,jobs):
    from A0010_native import enable
    enable();controls();p=W/f'A0010-3210-all-lower-flag{fi}.json';h=sha256(b''.join((W/f).read_bytes() for f in files)).hexdigest()
    z=json.loads(p.read_bytes()) if p.exists() else dict(source=h,prime=P,flag=FLAGS[fi],columns=['GX polynomial only']+['h'+str(i) for i in range(8)],values={},summary={})
    assert z['source']==h
    pilot=W/f'A0010-3210-extended-flag{fi}.json'
    old=json.loads(pilot.read_bytes())['values'] if pilot.exists() else {}
    def save():
        tmp=p.with_suffix('.partial');tmp.write_text(json.dumps(z,separators=(',',':')));robust(tmp,p)
    for j in jobs:
        if str(j) in z['summary']:continue
        k=4 if j==3 else j-3;r=k%2;hits=[]
        for th in ([1,2,3,4,5,6,7,9] if r else [0,1,2,3,4,5,6,7,9]):
            controls();direct=shortlist(j,th,fi)
            if direct is None:continue
            acc=[]
            for i in range(7):
                if i==j:continue
                key=f'{j}-{th}-{i}'
                if key not in z['values']:
                    controls();t0=perf_counter();L,R,tests=blocks(j,i,th,fi,direct);t1=perf_counter()
                    arr=allcols(L,R,tests)
                    if key in old and list(direct)==old[key]['direction']:
                        compact=np.column_stack((arr[:,1:3],arr[:,1:]@np.array(mix).T%P))
                        assert compact.tolist()==old[key]['values'],('independent 4-column cut',key,compact.tolist(),old[key])
                    z['values'][key]=dict(values=arr.tolist(),times=[round(t1-t0,2),round(perf_counter()-t1,2)],direction=direct);save()
                    print(key,z['values'][key],flush=True)
                acc.append(z['values'][key]['values'])
            vals=np.array(acc).sum(axis=0)%P;hits.append((th*th,(vals*pow(th if r else 1,-1,P)%P).tolist()))
            if len(hits)==3-r:break
        if len(hits)!=3-r:raise RuntimeError('insufficient regular angular directions')
        xs,ys=zip(*hits);v=coefficient(xs,ys,(k-r)//2)
        if not r and j!=3:assert not any(coefficient(xs,ys,2)[0]),'gravitino degree must be at most three'
        z['summary'][str(j)]=v;save();print('projected',j,v,flush=True)
if __name__=='__main__':run(int(sys.argv[1]),list(map(int,sys.argv[2:])) or [3,6,5,4])

