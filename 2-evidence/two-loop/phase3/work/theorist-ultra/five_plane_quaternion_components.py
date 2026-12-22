"""The two component involutions in the third SU(2) of 2 tensor 2 tensor 2 inside the five-dimensional R-symmetry."""
from five_plane_four_branches import *
from five_plane_boundary_polarizations import factor
@cache
def gl_full(gamma):
    s=gamma[0];source=gl(gamma);out=[]
    for h in source:
        for d in range(-s,s-h[0]+1):
            lam=tuple(v+d for v in h)
            if (sum(lam)-sum(gamma))%2:continue
            m=branching(gamma,tuple(x+4 for x in lam))
            if m:out.append((h,sum(lam),m))
    assert sum(m*dimA(h) for h,d,m in out)==dimC(gamma)
    return out
@cache
def branch3(gamma,spin):
    out=[Counter() for _ in range(6)];a=2*spin
    for h,d,m in gl_full(gamma):
        A=schur2(h)
        for i,l in enumerate((0,2,4,6,8,10)):
            b=2*l;coef=A.get((a,b),0)-A.get((a+2,b),0)-A.get((a,b+2),0)+A.get((a+2,b+2),0)
            if coef:out[i][d]+=coef*m
    rows=[]
    for v in out:
        assert all(not t%2 and v[-t]==u for t,u in v.items());vv={j:v[2*j]-v[2*j+2] for j in range(1+max(v,default=0)//2)}
        assert min(vv.values(),default=0)>=0
        raw=sum((2*j+1)*m for j,m in vv.items())
        tr=sum((-1)**j*m for j,m in vv.items());assert (raw-tr)%4==0 and (raw+3*tr)%4==0
        rows.append([raw,(raw+3*tr)//4,(raw-tr)//4])
    return rows
def run(save):
    B=ROOT/'five-plane-reduced-labels.json';J=ROOT/'five-plane-boundary-jet.json';out=[]
    for item in load(B)['rows']:
        n=item['n'];s=n-4;bb=[(v[0],v[2]) for v in item['rows']];jj=next(([(v['beta'],v['upper']) for v in a['cells']] for a in load(J)['arities'] if a['n']==n),[])
        row=[]
        for order,coeffs in enumerate((bb,jj)):
            sectors=[];sums=[0]*5
            for beta,L in coeffs:
                gam=tuple(s-sum(t>=i for t in beta) for i in (4,3,2,1));q=branch3(gam,order)[1:]
                old=factor(gam)[1] if order else [internal(gam)[2][l] for l in (2,4,6,8,10)]
                assert old==[v[0] for v in q]
                final=[v[2] if order else max(v[1],v[2]) for v in q]
                sectors.append(dict(beta=beta,label=L,components=q,native=final));sums=[a+L*b for a,b in zip(sums,final)]
            row.append(dict(order=order,rows=sectors,native=sums))
        out.append(dict(n=n,orders=row));print(n,row[0]['native'],row[1]['native'],sum(row[1]['native']),flush=True)
    z=dict(input_sha256={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),B,J,ROOT/'five_plane_four_branches.py',ROOT/'five_plane_polarizations.py')},arities=out)
    if save:(ROOT/'five-plane-quaternion-components.json').write_text(json.dumps(z,separators=(',',':'))+'\n',encoding='ascii')
if __name__=='__main__':run('--save' in sys.argv)
