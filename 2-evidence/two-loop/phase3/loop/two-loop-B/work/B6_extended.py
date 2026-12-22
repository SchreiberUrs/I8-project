"""All raw Fock degrees on one common angular deformation at every emitter."""
import A0010_allpull as ap
import A0010_flags as af
import A0010_thin as thin
from B6_central3321 import DOC,K,FLAGS,DIRS,XI,F,P,np,cache,Path,W,controls,json,sys,sha256
from A0010_modfast import fast,covariants,frame
from time import process_time
@cache
def rows(name,b):
    r=int(name[0]);name=name[1:];j=int(name[-1])
    den=DOC[r]['denominators'][name];dz=DOC[r]['channels'][name][b]
    data=[(tuple(sorted(((int(k)>>(8*f))&255 for f in range(4)),key=lambda x:((x>>(2*j))&3)!=2)),v*pow(den,-1,P)%P) for k,v in dz.items()]
    if not data:return [],[],None
    words=sorted({x for seq,v in data for x in seq});ix={x:i for i,x in enumerate(words)}
    ds=[(tuple(ix[x] for x in seq),v) for seq,v in data]
    l=sorted({q[:2] for q,v in ds});rr=sorted({q[2:] for q,v in ds});li={q:i for i,q in enumerate(l)};ri={q:i for i,q in enumerate(rr)}
    A=np.zeros((len(l),len(rr)),np.int64)
    for q,v in ds:A[li[q[:2]],ri[q[2:]]]+=v
    return words,[np.array(l).T,np.array(rr).T],A%P
ap.rows=rows
def evalone(j,i,th,flag,direct,engine):
    L,R,rf,pre,s=frame(j,i,4,th,XI,FLAGS[flag],direct)
    forms=covariants(L,R) if engine=='thin' else None
    if engine=='thin':
        H=thin.make(forms);central=fast(forms)
    else:
        from B6_allsextic import evaluate as full
        H=full(L,R);central=None
    out=[]
    for r in range(2):
        grp=[]
        for spin,name in [(3,'psi'),(4,'lowgrav' if j==3 else 'grav')]:
            ws=ap.pull_sectors(str(r)+name+str(j-3),j,i,rf,s)
            idx=F.coords.index((spin-2,*F.shape_[1:]))
            def value(v):return F.mul(v%P,F.const(pre).v)[idx].tolist()
            val=sum(F.mul(z,w[:,None,:]).sum(axis=-1)%P for z,w in zip(H,ws))
            grp.append((value(F.mul(central,ws[2][:,None,:]).sum(axis=-1)) if central is not None else [])+value(val))
        out.append(grp)
    return out
def run(fi,engine,jobs):
    p=W/f'B6-3321-{engine}-flag{fi}.json'
    inputs=[Path(__file__).name,'B6-3321-coherent.json','B6_central3321.py','A0010_allpull.py','A0010_flags.py','A0010_thin.py','A0010_modstate.py','A0010_modfast.py','A0010_modcut.py','A0010_modjet.py']
    if engine!='thin':inputs+=['B6_allsextic.py']
    digest=sha256(b''.join((W/n).read_bytes() for n in inputs)).hexdigest()
    doc=json.loads(p.read_bytes()) if p.exists() else dict(inputs=digest,prime=P,flag=FLAGS[fi],values={},summary={});assert doc['inputs']==digest
    def save():p.write_text(json.dumps(doc,separators=(',',':'))+'\n')
    for j in jobs:
        xs=[];ys=[]
        for th in (0,1,2,3,4,5,6,7,-1,-2,-3,9,10,11):
            controls();direc=af.shortlist(j,th,fi)
            if direc is None:continue
            vals=[]
            for i in range(7):
                if i==j:continue
                key=f'{j}/{th}/{i}'
                if key not in doc['values']:
                    controls();t=process_time();v=evalone(j,i,th,fi,direc,engine)
                    doc['values'][key]=dict(v=v,dir=direc,cpu=round(process_time()-t,2));save()
                    print(key,v,flush=True)
                vals.append(doc['values'][key]['v'])
            xs.append(th);ys.append((np.array(vals).sum(axis=0)%P).tolist())
            if len(xs)==5:break
        assert len(xs)==5
        assert not np.any(np.array(af.coefficient(xs,ys,4))[:,0]),'spin 3/2 coherent degree'
        doc['summary'][str(j)]=af.coefficient(xs,ys,4-K[j-3]);save()
        print('all attachments',j,doc['summary'][str(j)],flush=True)
if __name__=='__main__':run(int(sys.argv[1]),sys.argv[2],list(map(int,sys.argv[3:])) or [3,4,5,6])

