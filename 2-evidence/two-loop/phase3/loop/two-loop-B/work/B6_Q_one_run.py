"""Exact coherent coefficients of the initialized and eight homogeneous physical channels."""
from B6_Q_one_contacts import evaluate
from B6_exact_pull import W,af,controls,Path,json,sys,np,fmpq,sha256
from B6_io import save
from time import process_time
def run(fi,group,jobs):
    assert group=='3111';row=0
    import B6_exact_pull as ep
    if group=='3111':
        ep.DOC=json.loads((W/'B6-3111-coherent.json').read_bytes());K=(1,3,1,1)
        ep.cut.alpha={3+t:3-k for t,k in enumerate(K)}
    else:K=(1,3,3,2)
    files=[f'B6-{group}-coherent.json','B6_Q_one_run.py','B6_Q_one_contacts.py','B6_Q_volumes.py','B6_Q_project.py','B6_Q_contacts.py','B6_exact_six.py','B6_exact_pull.py','B6_exact_ops.py','B6_ratjet.py']
    md5=sha256(b''.join((W/n).read_bytes() for n in files)).hexdigest()
    fp=W/f'B6-{group}-rational-one-{fi}.json'
    doc=json.loads(fp.read_bytes()) if fp.exists() else dict(inputs=md5,values={},summary={})
    assert doc['inputs']==md5
    path=W/f'B6-{group}-full-flag{fi}.json';base=json.loads(path.read_bytes()) if path.exists() else None
    gpath=W/(f'B6-3321-GX-fast-flag{fi}.json' if group=='3321' else f'B6-3111-GX-flag{fi}.json')
    gx=json.loads(gpath.read_bytes()) if gpath.exists() else None
    arch=json.loads((W/f'B6-3111-all-flag{fi}.json').read_bytes())
    residue=lambda x:int(x.p)%65537*pow(int(x.q)%65537,-1,65537)%65537
    for j in jobs:
        if str(j) in doc['summary']:continue
        k=4-K[j-3];r=k%2;xs=[];ys=[]
        for th in range(r,9):
            controls();direc=af.shortlist(j,th,fi)
            if direc is None:continue
            sum0=np.zeros((1,2,9),dtype=object)
            for i in range(7):
                if i==j:continue
                controls();key=f'{j}/{th}/{i}'
                if key not in doc['values']:
                    st=process_time();v=np.array(evaluate(j,i,th,fi,direc,row),dtype=object)
                    mod=np.vectorize(residue,otypes=[int])(v)
                    test=np.array(arch['values'][key]['poly'])[row:row+1];assert np.array_equal(mod,np.concatenate((test[:,:,1:],test[:,:,:1]),axis=2)),key
                    if base and key in base['values']:assert np.array_equal(mod[:,:,:8],base['values'][key]['v'][row:row+1]),key
                    if gx and key in gx['values']:assert np.array_equal(mod[:,:,8],gx['values'][key]['contact'][row:row+1]),key
                    doc['values'][key]=dict(v=np.vectorize(str,otypes=[object])(v).tolist(),dir=direc,cpu=round(process_time()-st,2))
                    save(fp,doc);print(key,doc['values'][key]['cpu'],flush=True)
                sum0+=np.vectorize(fmpq,otypes=[object])(np.array(doc['values'][key]['v'],dtype=object))
            xs.append(th**2);ys.append(sum0*fmpq(1,th if r else 1))
            if len(xs)==3-r:break
        assert len(xs)==3-r
        out=np.zeros((1,2,9),dtype=object)
        for x,y in zip(xs,ys):
            a=[1];d=1
            for z in xs:
                if z==x:continue
                a=[n-z*b for n,b in zip([0]+a,a+[0])];d*=x-z
            out+=y*fmpq(a[(k-r)//2],d)
        if base and str(j) in base['summary']:assert np.array_equal(np.vectorize(residue,otypes=[int])(out[:,:,:8]),base['summary'][str(j)][row:row+1])
        doc['summary'][str(j)]=np.vectorize(str,otypes=[object])(out).tolist();save(fp,doc);print('projected',j,doc['summary'][str(j)],flush=True)
if __name__=='__main__':run(int(sys.argv[1]),sys.argv[2],list(map(int,sys.argv[3:])) or [3,6,4,5])



