"""Reconstruct all characteristic-zero 3330 angular coefficients independently
from the saved rational currents and oriented 4+5 return wall."""
from A0010_verify_matrix import W,read,controls
from A0010_residual import inverse
from fractions import Fraction as Q
from math import prod
import json
def main():
    controls();f=read(W/'A0010-3330-rational-contacts-0.json');p=read(W/'A0010-3330-rational-poles-0.json')
    ref=read(W/'A0010-3330-reference-0.json');absolute=read(W/'A0010-absolute.json')
    assert len(f['values'])==len(p['values'])==54 and set(f['values'])==set(p['values'])==set(ref['values'])
    sums=[]
    for j in range(3,7):
        th=sorted({int(k.split('-')[1]) for k in f['values'] if k.startswith(str(j)+'-')})
        rows=[]
        for t in th:
            v=[]
            for i in range(7):
                if i==j:continue
                key=f'{j}-{t}-{i}';a=list(map(Q,f['values'][key]['values']));raw=p['values'][key]
                poles=list(map(Q,raw['parts']));assert len(poles)==10 and sum(poles)==Q(raw['total'])
                v.append([a[0],sum(poles),*a[1:]])
            rows.append([sum(vs)/int(t if j!=3 else 1) for vs in zip(*v)])
        coeff=inverse([[Q(t*t)**i for i in range(len(th))] for t in th])[2 if j==3 else 0]
        v=[sum(a*b for a,b in zip(coeff,col)) for col in zip(*rows)]
        prior=[Q(f['summary'][str(j)][0]),Q(p['summary'][str(j)]),*map(Q,f['summary'][str(j)][1:])]
        assert v==prior
        sums.append(v)
    a,b=ref['flag'][0];norm=prod((-b,a,b-a));v=[sum(vs)/norm for vs in zip(*sums)]
    assert v==[0,0,0,-1512,0,0,0,0,0,0]
    assert absolute['exact_absolute_incidence']==-1 and len(absolute['fixtures'])==18
    wall=Q(absolute['oriented_normalized_wall']);fixed=v[0]+v[1]+wall
    assert fixed==-36 and fixed-v[3]/42==0
    return dict(field='Q',flag=ref['flag'],angular_attachments=len(f['values']),physical_internal_splits=540,
                regular_polynomial=str(v[0]),ordered_inner_exchange=str(v[1]),oriented_outer_wall=str(wall),
                fixed_GX=str(fixed),homogeneous=list(map(str,v[2:])),fixed_minus_h1_over_42='0')
def cold():
    from A0010_Qcontact import runone
    from A0010_chart import install
    from A0010_flags import shortlist
    from A0010_Qpoles import pick,B
    install();B.cut.alpha={3:3,4:0,5:0,6:0}
    c=read(W/'A0010-3330-rational-contacts-0.json')['values'];p=read(W/'A0010-3330-rational-poles-0.json')['values']
    for k,row in c.items():
        controls();j,th,i=map(int,k.split('-'))
        z=runone(j,i,th,0)
        assert z['values']==row['values'] and z['rational_orbits']==row['rational_orbits'],k
        out=pick(j,i,th,0,shortlist(j,th,0))
        assert list(map(str,out))==p[k]['parts'],k
    return dict(recomputed_rational_contacts=len(c),recomputed_rational_poles=10*len(p),reconstructed=main())
if __name__=='__main__':
    import sys
    print(json.dumps(cold() if sys.argv[1:]==['--cold'] else main(),indent=2))

