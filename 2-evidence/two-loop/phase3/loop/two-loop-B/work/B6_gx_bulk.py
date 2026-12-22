"""A complete common-flag GX calculation, with a second ordered-division implementation."""
from B6_gxrun import local,contact,ex,enable,Path,P,process_time,json,os,np,sys,sha256,W
from B6_gx_fast import compute
from B6_io import save
def run(f,jobs):
    enable();contact.install()
    names=['B6_gx_bulk.py','B6_gxrun.py','B6_gx_fast.py','B6_gx_pole.py','B6_gx_contact.py','B6_ordered_jet.py','B6_native.py','B6-3321-coherent.json','B6-A-native.json','B6_fulltensor.py','A0010_ordered.py','A0010_volumes.py']
    digest=sha256(b''.join((W/n).read_bytes() for n in names)).hexdigest();path=W/f'B6-3321-GX-fast-flag{f}.json'
    doc=json.loads(path.read_bytes()) if path.exists() else dict(inputs=digest,flag=ex.FLAGS[f],values={},summary={})
    assert doc['inputs']==digest
    other=W/f'B6-3321-GX-inner-flag{f}.json';old=json.loads(other.read_bytes())['values'] if other.exists() else {}
    for j in jobs:
        if str(j) in doc['summary']:continue
        xs=[];ys=[]
        for th in (0,1,2,3,4,5,6,7,-1,-2,-3,9,10,11):
            ex.controls();direc=ex.af.shortlist(j,th,f)
            if direc is None:continue
            v=[]
            for i in range(7):
                if i==j:continue
                ex.controls();key=f'{j}/{th}/{i}'
                if key not in doc['values']:
                    st=process_time();c=local(j,i,th,f,direc);w,d=compute(j,i,th,f,direc)
                    row=dict(dir=direc,contact=c,poles=w,by_triple=d,cpu=round(process_time()-st,2))
                    if key in old:
                        for n in ('contact','poles','by_triple'):
                            if n in old[key]:assert row[n]==old[key][n],(key,n)
                    doc['values'][key]=row;save(path,doc)
                    print(key,c,w,flush=True)
                rec=doc['values'][key];v.append([rec['contact'],rec['poles']])
            xs.append(th);ys.append((np.array(v).sum(axis=0)%P).tolist())
            if len(xs)==5:break
        assert len(xs)==5
        k=4-ex.K[j-3];proj=np.array(ex.af.coefficient(xs,ys,k))
        p4=np.array(ex.af.coefficient(xs,ys,4)).sum(axis=0)%P
        doc['summary'][str(j)]=dict(contact=proj[0].tolist(),poles=proj[1].tolist(),fourth_psi=p4[:,0].tolist())
        save(path,doc);print('mark',j,doc['summary'][str(j)],flush=True)
if __name__=='__main__':run(int(sys.argv[1]),list(map(int,sys.argv[2:])) or [3,6,4,5])
