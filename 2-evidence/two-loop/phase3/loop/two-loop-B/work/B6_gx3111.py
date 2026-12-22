"""Complete 3111 reference, with its zero outer 4D wall and full 5D inner poles."""
from B6_gx_bulk import ex,contact,local,compute,P,np,W,json,sys,sha256,process_time,save
from B6_3111_lower import install,K
import B6_gx_pole as gp
def run(f,jobs):
    install();contact.install();gp.DOC=ex.DOC;gp.probes.cache_clear()
    inputs=['B6_gx3111.py','B6_gx_bulk.py','B6_gxrun.py','B6_gx_fast.py','B6_gx_pole.py','B6_gx_contact.py','B6_3111_lower.py','B6-3111-coherent.json','B6-3111-wall.json','A0010_ordered.py','B6_fulltensor.py']
    digest=sha256(b''.join((W/n).read_bytes() for n in inputs)).hexdigest();path=W/f'B6-3111-GX-flag{f}.json'
    doc=json.loads(path.read_bytes()) if path.exists() else dict(inputs=digest,flag=ex.FLAGS[f],values={},summary={})
    assert doc['inputs']==digest
    for j in jobs:
        if str(j) in doc['summary']:continue
        xs=[];ys=[]
        for th in range(1,9):
            ex.controls();direc=ex.af.shortlist(j,th,f)
            if direc is None:continue
            vs=[]
            for i in range(7):
                if i==j:continue
                ex.controls();key=f'{j}/{th}/{i}'
                if key not in doc['values']:
                    t=process_time();a=local(j,i,th,f,direc);z,d=compute(j,i,th,f,direc,(3,4,5,6))
                    doc['values'][key]=dict(dir=direc,contact=a,poles=z,by_triple=d,cpu=round(process_time()-t,2));save(path,doc)
                    print(key,a,z,flush=True)
                y=doc['values'][key];vs.append([y['contact'],y['poles']])
            xs.append(th**2);ys.append((np.array(vs).sum(axis=0)*pow(th,-1,P)%P).tolist())
            if len(xs)==2:break
        assert len(xs)==2
        proj=ex.af.coefficient(xs,ys,(3-K[j-3])//2);doc['summary'][str(j)]=dict(contact=proj[0],poles=proj[1])
        save(path,doc);print('mark',j,doc['summary'][str(j)],flush=True)
if __name__=='__main__':run(int(sys.argv[1]),list(map(int,sys.argv[2:])) or [3,6,5,4])
