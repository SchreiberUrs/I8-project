"""Reconstruct the initialized 3321 read, including the oriented outer walls."""
from pathlib import Path
from hashlib import sha256
import json,numpy as np,sys
P=65537;W=Path(__file__).parent
def run(fi):
    names=[f'B6-3321-GX-fast-flag{fi}.json','B6-3321-wall-correction.json','B6-3321-coherent.json','B6-3321-global-minor.json']
    source,wall,dets,minor=[json.loads((W/n).read_bytes()) for n in names]
    assert len(source['values'])==120 and set(source['summary'])==set('3456')
    ctr=source['summary'];s,b=[np.array([v[k] for v in ctr.values()],dtype=np.int64).sum(axis=(0,2))%P for k in ('contact','poles')]
    assert all(v['fourth_psi']==[0,0] for v in ctr.values())
    fix=wall['flags'][fi];w=np.array(list(map(int,fix['total'])),np.int64)
    C=fix['C'];val=(s+b+w)%P;norm=val*pow(int(C)%P,-1,P)%P
    out=dict(prime=P,C=C,contact=s.tolist(),inner_poles=b.tolist(),outer_wall=w.tolist(),total=val.tolist(),normalized=norm.tolist(),row_combination=int((11*norm[0]+norm[1])%P),inputs={n:sha256((W/n).read_bytes()).hexdigest() for n in names})
    (W/f'B6-3321-GX-result-flag{fi}.json').write_text(json.dumps(out,indent=1)+'\n');print(out)
if __name__=='__main__':run(int(sys.argv[1]) if sys.argv[1:] else 0)
