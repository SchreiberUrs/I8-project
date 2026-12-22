"""Reconstruct 3111 rational reads from independent per-mark worker receipts."""
from pathlib import Path
from fractions import Fraction as Q
from hashlib import sha256
import numpy as np,json
W=Path(__file__).parent
P=65537
rat=np.vectorize(Q,otypes=[object]);st=np.vectorize(str,otypes=[object])
mod=np.vectorize(lambda z:z.numerator*pow(z.denominator%P,-1,P)%P,otypes=[int])

def run():
    files=[W/'B6-3111-rational-dual-0.json',W/'B6-3111-rational-dual-peer-0.json',W/'B6-3111-Q-poles-0.json',W/'B6-3111-all-flag0.json',W/'B6-3111-wall.json']
    copies=[json.loads(x.read_bytes()) for x in files]
    first,second,poles,check,wall=copies
    assert first['inputs']==second['inputs']
    assert len(wall['excluded'])==35 and len(poles['values'])==48
    src={};overlap=0
    for group in (first,second):
        for key,v in group['values'].items():
            if key in src:
                assert v['dir']==src[key]['dir'] and v['v']==src[key]['v'];overlap+=1
            src[key]=v
    assert set(src)==set(poles['values'])==set(check['values']) and len(src)==48
    lower={};gx={};ell=rat([0,0])
    for j in (3,4,5,6):
        pp=[];qq=[]
        for th in (1,2):
            contact=np.full((2,2,9),Q(0),dtype=object);exchange=np.full((2,2),Q(0),dtype=object)
            for i in range(7):
                if i==j:continue
                key=f'{j}/{th}/{i}';whole=rat(src[key]['v']);ep=rat(poles['values'][key]['values'])
                assert src[key]['dir']==check['values'][key]['dir']
                ref=np.asarray(check['values'][key]['poly'])
                assert np.array_equal(mod(whole),ref[:,:,[1,2,3,4,5,6,7,8,0]])
                assert np.array_equal(mod(ep),check['values'][key]['poles'])
                contact+=whole;exchange+=ep
            pp.append(contact/th);qq.append(exchange/th)
        # Angular powers are odd and at most cubic. Coordinate j=4
        # selects theta, the other three select theta cubed.
        coeff=lambda u:(4*u[0]-u[1])/3 if j==4 else (u[1]-u[0])/3
        v=coeff(pp);e=coeff(qq)
        assert np.array_equal(e,rat(poles['summary'][str(j)]))
        for group in (first,second):
            if str(j) in group['summary']:assert np.array_equal(v,rat(group['summary'][str(j)]))
        vtot=v.sum(axis=1);lower[str(j)]=vtot[:,:8];gx[str(j)]=vtot[:,8]
        ell+=e.sum(axis=1)
        physical=v.copy();physical[:,:,8]+=e
        assert np.array_equal(mod(physical),np.asarray(check['summary'][str(j)])[:,:,[1,2,3,4,5,6,7,8,0]])
    homogeneous=sum(lower.values());poly=sum(gx.values());total=poly+ell
    matrix=np.column_stack((homogeneous,total))
    assert all(7*y==12*x for x,y in zip(*matrix))
    inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in [*files,Path(__file__)]}
    out=dict(normalization=1,overlap_Q_contacts=overlap,homogeneous=st(homogeneous).tolist(),GX_polynomial=st(poly).tolist(),GX_wall=['0','0'],GX_inner_exchange=st(ell).tolist(),GX=st(total).tolist(),labelled_Bose_ratio='12/7',inputs=inputs)
    (W/'B6-3111-rational-reads-0.json').write_text(json.dumps(out,indent=1)+'\n')
    print(out,flush=True)
if __name__=='__main__':run()

