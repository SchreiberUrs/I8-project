"""Compute all nine polynomial 3111 columns using transposed jets and rational GX exchange."""
from B6_3111_lower import install,ex,K,W,P,np,json,sha256,sys
from B6_dual_eval import evaluate
from B6_gx_fast import compute
from B6_io import save
from time import process_time
import B6_gx_pole as gp
def run(fi,jobs):
    install();gp.DOC=ex.DOC;gp.probes.cache_clear()
    eps=['B6_3111_all.py','B6_dual_eval.py','B6_gx_fast.py','B6_gx_pole.py','A0010_ordered.py','A0010_totalcontact.py','A0010_boseplan.py','B6-3111-coherent.json','B6-3111-wall.json']
    digest=sha256(b''.join((W/n).read_bytes() for n in eps)).hexdigest();path=W/f'B6-3111-all-flag{fi}.json'
    doc=json.loads(path.read_bytes()) if path.exists() else dict(inputs=digest,flag=ex.FLAGS[fi],values={},summary={})
    assert doc['inputs']==digest
    base=W/f'B6-3111-full-flag{fi}.json'
    for j in jobs:
        if str(j) in doc['summary']:continue
        xs=[];ys=[]
        for th in range(1,9):
            ex.controls();direct=ex.af.shortlist(j,th,fi)
            if direct is None:continue
            vals=[]
            for i in range(7):
                if i==j:continue
                ex.controls();key=f'{j}/{th}/{i}';row=doc['values'].setdefault(key,dict(dir=direct));assert list(row['dir'])==list(direct)
                if 'poly' not in row:
                    v,t=evaluate(j,i,th,fi,direct)
                    if base.exists():
                        old=json.loads(base.read_bytes())['values']
                        if key in old:assert np.array_equal(np.array(v)[:,:,1:],old[key]['v'])
                    row.update(poly=v,times=t);save(path,doc)
                if 'poles' not in row:
                    st=process_time();z,d=compute(j,i,th,fi,direct,(3,4,5,6))
                    row.update(poles=z,by_triple=d,pole_cpu=round(process_time()-st,2));save(path,doc)
                v=np.array(row['poly']);v[:,:,0]=(v[:,:,0]+np.array(row['poles']))%P;vals.append(v)
                print(key,row['times'],row['pole_cpu'],flush=True)
            xs.append(th**2);ys.append((np.array(vals).sum(axis=0)*pow(th,-1,P)%P).tolist())
            if len(xs)==2:break
        assert len(xs)==2
        doc['summary'][str(j)]=ex.af.coefficient(xs,ys,(3-K[j-3])//2);save(path,doc)
        print('projected',j,doc['summary'][str(j)],flush=True)
if __name__=='__main__':run(int(sys.argv[1]),list(map(int,sys.argv[2:])) or [3,5,6,4])
