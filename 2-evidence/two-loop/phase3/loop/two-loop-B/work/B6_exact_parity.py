"""Characteristic-zero 3321 reconstruction using the chiral-degree parity of the coherent polynomial."""
from B6_exact_pull import W,K,af,controls,evaluate,process_time,Path,json,sys,np,fmpq,sha256
import os
def run(flag,jobs):
    raw=json.loads((W/f'B6-3321-full-flag{flag}.json').read_bytes())
    names=['B6_exact_parity.py','B6_exact_pull.py','B6_exact_six.py','B6_exact_ops.py','B6_ratjet.py','A0010_rect.py','B6-3321-coherent.json']
    h=sha256(b''.join((W/n).read_bytes() for n in names)).hexdigest()
    p=W/f'B6-3321-Q-flag{flag}.json'
    doc=json.loads(p.read_bytes()) if p.exists() else dict(inputs=h,flag=raw['flag'],values={},summary={})
    assert doc['inputs']==h
    def save():
        tmp=p.with_suffix('.partial');tmp.write_text(json.dumps(doc,separators=(',',':'))+'\n');os.replace(tmp,p)
    def residue(x):return int(x.p)%65537*pow(int(x.q)%65537,-1,65537)%65537
    for j in jobs:
        if str(j) in doc['summary']:continue
        k=4-K[j-3];r=k%2;xs=[];ys=[]
        for th in range(r,6):
            keys=[f'{j}/{th}/{i}' for i in range(7) if i!=j]
            if not all(q in raw['values'] for q in keys):continue
            sum0=np.zeros((2,2,8),dtype=object)
            for key in keys:
                controls();slot=raw['values'][key];i=int(key.split('/')[-1]);direc=slot['dir']
                if key not in doc['values']:
                    f0=W/f'B6-rational-check-{j}-{i}-{th}-{flag}.json'
                    if f0.exists():
                        box=json.loads(f0.read_bytes());assert box['direction']==direc
                        v=np.array([[[fmpq(x) for x in z] for z in y] for y in box['values']],dtype=object);tm=0
                    else:
                        st=process_time();v=np.array(evaluate(j,i,th,flag,direc),dtype=object);tm=round(process_time()-st,2)
                    assert np.array_equal(np.vectorize(residue,otypes=[int])(v),slot['v'])
                    doc['values'][key]=dict(v=np.vectorize(str,otypes=[object])(v).tolist(),cpu=tm);save();print(key,tm,flush=True)
                sum0+=np.vectorize(fmpq,otypes=[object])(np.array(doc['values'][key]['v'],dtype=object))
            xs.append(th**2);ys.append(sum0*fmpq(1,th if r else 1))
            if len(xs)==3-r:break
        assert len(xs)==3-r
        out=np.zeros((2,2,8),dtype=object)
        for x,y in zip(xs,ys):
            a=[1];d=1
            for z in xs:
                if z==x:continue
                a=[n-z*b for n,b in zip([0]+a,a+[0])];d*=x-z
            out+=y*fmpq(a[(k-r)//2],d)
        assert np.array_equal(np.vectorize(residue,otypes=[int])(out),raw['summary'][str(j)])
        doc['summary'][str(j)]=np.vectorize(str,otypes=[object])(out).tolist();save();print('mark',j,doc['summary'][str(j)],flush=True)
if __name__=='__main__':run(int(sys.argv[1]),list(map(int,sys.argv[2:])) or [3,6,4,5])
