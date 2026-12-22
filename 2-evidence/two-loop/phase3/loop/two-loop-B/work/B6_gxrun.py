"""Compute each initialized 3321 distinguished cut including its rational inner poles."""
from B6_gx_pole import compute
import B6_gx_contact as contact
import B6_fulltensor as full
import B6_extended as ex
from B6_native import enable
from time import process_time
from pathlib import Path
from hashlib import sha256
import sys,json,os,numpy as np
W=Path(__file__).parent;P=65537
def local(j,i,t,f,d):
    L,R,rf,pre,s=ex.frame(j,i,4,t,ex.XI,ex.FLAGS[f],d)
    z=full.evaluate(L,R);out=[]
    for r in range(2):
        rr=[]
        for spin,n in ((3,'psi'),(4,'lowgrav' if j==3 else 'grav')):
            ws=ex.ap.pull_sectors(str(r)+n+str(j-3),j,i,rf,s)
            idx=ex.F.coords.index((spin-2,*ex.F.shape_[1:]))
            a=sum(ex.F.mul(h[:,0],v).sum(axis=-1)%P for h,v in zip(z,ws))
            rr.append(int(ex.F.mul(a%P,ex.F.const(pre).v)[idx]))
        out.append(rr)
    return out
def run(f,jobs,single=None):
    enable();contact.install()
    names=['B6_gxrun.py','B6_gx_pole.py','B6_gx_contact.py','B6_ordered_jet.py','B6_native.py','B6-3321-coherent.json','B6-A-native.json','B6_fulltensor.py']
    digest=sha256(b''.join((W/p).read_bytes() for p in names)).hexdigest();path=W/f'B6-3321-GX-inner-flag{f}.json'
    doc=json.loads(path.read_bytes()) if path.exists() else dict(inputs=digest,flag=ex.FLAGS[f],values={},summary={})
    assert doc['inputs']==digest
    def save():
        q=path.with_suffix('.partial');q.write_text(json.dumps(doc,separators=(',',':'))+'\n');os.replace(q,path)
    for j in jobs:
        xs=[];ys=[]
        for theta in (0,1,2,3,4,5,6,7,-1,-2,-3,9,10,11):
            if single and theta!=single[0]:continue
            ex.controls();direc=ex.af.shortlist(j,theta,f)
            if direc is None:continue
            vv=[]
            for i in range(7):
                if i==j or single and i!=single[1]:continue
                ex.controls();key=f'{j}/{theta}/{i}';record=doc['values'].setdefault(key,dict(dir=direc))
                assert list(record['dir'])==list(direc)
                if 'contact' not in record:
                    st=process_time();record['contact']=local(j,i,theta,f,direc);record['contact_cpu']=round(process_time()-st,2);save()
                if 'poles' not in record:
                    st=process_time();v,details=compute(j,i,theta,f,direc);record['poles']=v;record['by_triple']=details
                    record['pole_cpu']=round(process_time()-st,2);save()
                vv.append((np.array(record['contact'])+np.array(record['poles']))%P)
                print(key,record['contact'],record['poles'],flush=True)
            if single:return
            xs.append(theta);ys.append((sum(vv)%P).tolist())
            if len(xs)==5:break
        assert len(xs)==5
        fourth=np.array(ex.af.coefficient(xs,ys,4))[:,0]
        doc['summary'][str(j)]=dict(projected=ex.af.coefficient(xs,ys,4-ex.K[j-3]),fourth_psi=fourth.tolist())
        save()
if __name__=='__main__':
    run(int(sys.argv[1]),[int(sys.argv[2])],list(map(int,sys.argv[3:])) or None)
