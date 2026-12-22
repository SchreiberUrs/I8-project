"""Recover rectangular central contact coefficients by polarized homogeneous slices.
Only polynomial stationary contact columns may use this multivariate polarization."""
from A0011_normal_radial import fit,P,W,controls,digest
from A0011_higher_blocks import choices,read
from A0010_resume import robust
from itertools import product
from math import comb,factorial,prod
from flint import nmod_mat
from pathlib import Path
import json,sys
def orders(j,i):
    return [1 if l==j else 3-k+int(l==3)+3*int(l==i) for l,k in enumerate((1,3,3,2),3)]
def polar(j,i,t,d,shift):
    m=orders(j,i);q=sum(m);v=[0,0]
    for h in product(*(range(x+1) for x in m)):
        controls();c=tuple(a+b for a,b in zip(shift,h));r=fit(j,i,c,t,tuple(d),q)
        w=prod(comb(a,b) for a,b in zip(m,h))*(-1)**(q-sum(h))
        v=[(a+w*b)%P for a,b in zip(v,r)]
    den=prod(map(factorial,m))
    return [a*pow(den,-1,P)%P for a in v]
def main(j):
    from A0011_transverse_rows import bw
    controls();path=W/f'A0011-B1-normal-central-{j}.json'
    files=[Path(__file__),*[W/n for n in ('A0011_normal_radial.py','A0011_normal_symbol.py','A0011_global_normal.py',
       'A0011-normal-root-map.json','A0011-folded-B1-6-0.json','A0011-normal-finite-6-0.json','A0011-normal-metric.json')],
       bw/'B7-small-velocity.json']
    sig={f.name:digest(f) for f in files};z=read(path) if path.exists() else dict(inputs=sig,mark=j,prime=P,roots={})
    assert sig==z['inputs'];finite=read(W/'A0011-normal-finite-6-0.json')
    assert finite['coeffs'][0]==read(W/'A0011-folded-B1-6-0.json')['B1_perpendicular_with_threefold_trace']
    def save():
        f=path.with_suffix('.partial');f.write_text(json.dumps(z,separators=(',',':')));robust(f,path)
    ts=choices(j);samples=[]
    for t,d in ts:
        sums=[0,0]
        for i in range(7):
            if i==j:continue
            k=f'{t}/{i}'
            if k not in z['roots']:
                v=polar(j,i,t,d,(2,3,5,7));r=dict(projected=v,degree=orders(j,i),direction=d)
                if t==1 and i in (0,3):
                    c=polar(j,i,t,d,(7,5,3,2));assert c==v,(j,i,t,c,v);r['shift_check']=c
                z['roots'][k]=r;save();print(j,k,v,flush=True)
            sums=[(a+b)%P for a,b in zip(sums,z['roots'][k]['projected'])]
        samples.append(sums)
    m=nmod_mat([[t**a for a in range(4)] for t,d in ts[:4]],P);coef=m.inv()*nmod_mat(samples[:4],P)
    t=ts[4][0];assert nmod_mat([[t**a for a in range(4)]],P)*coef==nmod_mat([samples[4]],P)
    z['angular_coefficients']=[list(map(int,row)) for row in coef.tolist()];z['projected']=z['angular_coefficients'][2 if j==6 else 1];save()
if __name__=='__main__':main(int(sys.argv[1]))
