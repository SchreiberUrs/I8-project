"""Characteristic-zero replay of all inner rational denominators on a prescribed soft ordering."""
from B6_Q_pole import pick,J,np,fmpq,af,W,json,sys
from B6_pole_degree import orders
import B6_gx_pole as gp
from B6_io import save
from B6_exact_pull import controls
from hashlib import sha256
from time import process_time
def run(fi,group,jobs):
    import B6_exact_pull as ep
    if group=='3111':
        K=(1,3,1,1);ep.DOC=json.loads((W/'B6-3111-coherent.json').read_bytes())
        ep.cut.alpha={3+i:3-k for i,k in enumerate(K)};order=(3,4,5,6)
        other=W/f'B6-3111-all-flag{fi}.json'
    else:K=(1,3,3,2);order=(3,6,4,5);other=W/f'B6-3321-GX-fast-flag{fi}.json'
    gp.DOC=ep.DOC;gp.probes.cache_clear();control=json.loads(other.read_bytes())
    names=[f'B6-{group}-coherent.json','B6_Q_exchanges.py','B6_pole_degree.py','B6_Q_order.py','B6_Q_pole.py','B6_exact_pull.py','B6_ratjet.py','B6_exact_ops.py']
    h=sha256(b''.join((W/n).read_bytes() for n in names)).hexdigest();path=W/f'B6-{group}-Q-poles-{fi}.json'
    doc=json.loads(path.read_bytes()) if path.exists() else dict(inputs=h,values={},summary={})
    assert doc['inputs']==h
    for j in jobs:
        if str(j) in doc['summary']:continue
        k=4-K[j-3];r=k%2;xs=[];ys=[]
        for th in range(r,9):
            controls();direct=af.shortlist(j,th,fi)
            if direct is None:continue
            v=np.zeros((2,2),dtype=object)
            for i in range(7):
                if i==j:continue
                controls();key=f'{j}/{th}/{i}'
                if key not in doc['values']:
                    st=process_time();bounds=orders(j,i,th,fi,direct,K,2,order)
                    vanish=all(x>c for a,cc in bounds.values() for x,c in zip(a,cc))
                    q=[[fmpq(0),fmpq(0)] for z in range(2)] if vanish else pick(j,i,th,fi,direct,order)
                    mod=[[int(z.p)%65537*pow(int(z.q)%65537,-1,65537)%65537 for z in row] for row in q]
                    assert mod==control['values'][key]['poles']
                    doc['values'][key]=dict(values=[[str(z) for z in row] for row in q],order_bounds=bounds,all_above=vanish,cpu=round(process_time()-st,2))
                    save(path,doc);print(key,doc['values'][key]['cpu'],flush=True)
                v+=np.array([[fmpq(z) for z in row] for row in doc['values'][key]['values']],dtype=object)
            xs.append(th**2);ys.append(v*fmpq(1,th if r else 1))
            if len(xs)==3-r:break
        assert len(xs)==3-r
        val=np.zeros((2,2),dtype=object)
        for x,y in zip(xs,ys):
            d=1;a=[1]
            for z in xs:
                if x==z:continue
                a=[n-z*b for n,b in zip([0]+a,a+[0])];d*=x-z
            val+=y*fmpq(a[(k-r)//2],d)
        doc['summary'][str(j)]=[[str(z) for z in row] for row in val];save(path,doc);print('mark',j,doc['summary'][str(j)],flush=True)
if __name__=='__main__':run(int(sys.argv[1]),sys.argv[2],list(map(int,sys.argv[3:])) or [3,6,4,5])

