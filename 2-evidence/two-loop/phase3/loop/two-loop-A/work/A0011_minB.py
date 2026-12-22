"""Independent rational reconstruction of the B and 3330 components
of the proposed simultaneous seven-field fill from the physical roots."""
from A0010_verify_matrix import W,controls,read
from A0010_residual import inverse
from replay_A0010 import digest
from fractions import Fraction as Q
import json
B=W.parents[1]/'two-loop-B/work'
def full(group):
    names=[f'B6-{group}-rational-dual-0.json',f'B6-{group}-Q-poles-0.json',f'B6-{group}-rational-reads-0.json']
    if group=='3111':names+=['B6-3111-rational-dual-peer-0.json','B6-3111-wall.json']
    else:names+=['B6-3321-wall-correction.json']
    data=[read(B/n) for n in names];base,poles,ref=data[:3];rows=dict(base['values']);overlap=0
    if group=='3111':
        for k,x in data[3]['values'].items():
            if k in rows:
                assert rows[k]['v']==x['v'] and rows[k]['dir']==x['dir'];overlap+=1
            rows[k]=x
        assert len(data[4]['excluded'])==35
        wall=[Q(0),Q(0)];degree=[3,1,3,3]
    else:
        fl=data[3]['flags'][0];assert fl['C']==ref['normalization']
        wall=[sum(map(Q,c))/fl['C'] for c in zip(*fl['by_hard'])]
        degree=[3,1,1,2]
    assert rows.keys()==poles['values'].keys() and len(rows)==(48 if group=='3111' else 54)
    field=[[Q(0)]*10 for _ in range(2)]
    for j,k in enumerate(degree,3):
        ts=sorted({int(h.split('/')[1]) for h in rows if h.startswith(str(j)+'/')});parity=k%2
        weights=inverse([[Q(t*t)**a for a in range(len(ts))] for t in ts])[(k-parity)//2]
        for t,w in zip(ts,weights):
            mult=w/(t if parity else 1)/ref['normalization']
            for i in range(7):
                if j==i:continue
                key=f'{j}/{t}/{i}'
                for idx,(em,eo) in enumerate(zip(rows[key]['v'],poles['values'][key]['values'])):
                    row=[sum(map(Q,col)) for col in zip(*em)]+[sum(map(Q,eo))]
                    assert len(row)==10
                    field[idx]=[p+mult*q for p,q in zip(field[idx],row)]
    H=[r[:8] for r in field];gx=[r[8]+r[9]+w for r,w in zip(field,wall)]
    assert H==[list(map(Q,r)) for r in ref['homogeneous']] and gx==list(map(Q,ref['GX']))
    vec=[0,12,2,8,0,-5,0,-8];dv=[sum(a*b for a,b in zip(r,vec))/504 for r in H]
    assert gx==dv,(group,gx,dv)
    return dict(contacts=len(rows),ordered_partitions=10*len(rows),duplicate_Q_agreements=overlap,
                homogeneous=[list(map(str,r)) for r in H],polynomial=[str(r[8]) for r in field],
                exchange=[str(r[9]) for r in field],wall=list(map(str,wall)),
                fixed=list(map(str,gx)),restoration=list(map(str,dv)),residual=['0','0'],
                inputs={n:digest(B/n) for n in names})
def main():
    controls();z={g:full(g) for g in ('3321','3111')};a=read(W/'A0010-Q3330.json')
    h=list(map(Q,a['homogeneous']));f=Q(a['fixed_GX'])
    v=sum(c*k for c,k in zip(h,[0,12,2,8,0,-5,0,-8]))/504
    assert f==v==-36
    mixed=[2*Q(x)+Q(y)-4*Q(q) for x,y,q in zip(z['3321']['homogeneous'][0]+z['3321']['fixed'][:1],
        z['3321']['homogeneous'][1]+z['3321']['fixed'][1:],h+[f])]
    assert not any(mixed)
    return dict(five_exact_rows=True,B=z,fixed_3330=str(f),fill_3330=str(v),mixed=list(map(str,mixed)))
if __name__=='__main__':print(json.dumps(main(),indent=2))
