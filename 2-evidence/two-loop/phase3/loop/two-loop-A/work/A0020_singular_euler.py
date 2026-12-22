"""Einstein Euler cancellation on two singular physical recoil channels, over Q."""
from itertools import permutations
from random import Random
from time import perf_counter
import json
import physical_gravitino_cut
from flint import fmpq, fmpq_mat, fmpq_series as Series, ctx
from A0019_upper_pencil import ROOT,upper_rows,chart,add,ip,sc,controls
from A0019_upper_tensor import waves,DUAL

D=tuple(map(int,DUAL));I=tuple(range(11))
def unit(i):return [int(j==i) for j in I]
def dot(a,b):return sum(a[i]*b[D[i]] for i in I)
def lin(*terms):return [sum(c*v[i] for c,v in terms) for i in I]
def trace(t):return sum(t[i][D[i]] for i in I)
def einstein(p,h):
    q=dot(p,p);tr=trace(h);d=[dot(row,p) for row in h];pd=dot(p,d)
    return [[q*h[i][j]-p[i]*d[j]-d[i]*p[j]+p[i]*p[j]*tr+int(D[i]==j)*(pd-q*tr) for j in I] for i in I]
def det(a):
    if not a:return 1
    if len(a)==1:return a[0][0]
    return sum((-1)**j*a[0][j]*det([row[:j]+row[j+1:] for row in a[1:]]) for j in range(len(a)))
def stress(f,g):
    m=[[dot(a,b) for b in g] for a in f]
    c=[[(-1)**(i+j)*det([r[:j]+r[j+1:] for r in m[:i]+m[i+1:]]) for j in range(4)] for i in range(4)]
    v=[[sum(c[i][j]*g[j][b] for j in range(4)) for b in I] for i in range(4)]
    t=[[sum(f[i][a]*v[i][b] for i in range(4)) for b in I] for a in I]
    md=det(m)
    return [[(t[a][b]+t[b][a]-int(D[a]==b)*md)/2 for b in I] for a in I]
def ss(q):return Series([fmpq(str(q))])
def ct(z):return z[0] if isinstance(z,Series) else z
def check_zero(z,n):return all(z[i]==0 for i in range(n))
def transverse(k,seed):
    rng=Random(seed);r=next(unit(i) for i in I if ct(dot(k,unit(i))))
    vs=[[rng.randrange(-2,3) for _ in I] for j in range(3)]
    v=[lin((1,b),(-dot(k,b)/dot(k,r),r)) for b in vs]
    assert all(check_zero(dot(k,t),4) for t in v)
    return [k]+v
def project(t,n):return sum(n[D[i]]*n[D[j]]*t[i][j] for i in I for j in I)/dot(n,n)
def run_case(mask,order,split,z,G,site,xs):
    w=Series([0,1]);wf=w**order
    basis=[[fmpq(str(z[0][j].get(i,0))) for i in I] for j in (0,2,4,5,8)]
    ids=chart()[0];inds=[k for k in range(8) if mask>>k&1]+[8,9]
    x=add([0]*5,*(ids[i] for i in inds if i in split));y=add([0]*5,*(ids[i] for i in inds if i not in split))
    a,b=site['a'],site['b']
    def K(v):return add(sc(ip(b,v,G),a),sc(-ip(a,v,G),b))
    u,v=K(x),K(K(x));f=2*w/(1+ss(site['delta'])*w*w)
    frame=[ss(xx+yy)+f*(ss(uu)+w*ss(vv)) for xx,yy,uu,vv in zip(x,y,u,v)]
    p=[sum(c*g[i] for c,g in zip(frame,basis)) for i in I];q=dot(p,p)
    assert q.valuation()==order
    # A moving null two-form split of this actual mixed momentum stays regular at the pole.
    # The four-form stress is a physical CJS two-form source, evaluated on auxiliary waves.
    j=next(j for j in range(5,10) if ct(dot(p,unit(j))))
    v=unit(j);u=unit(5+(j-4)%5)
    k=lin((1,u),((q/2-dot(p,u))/dot(p,v),v));r=lin((1,p),(-1,k))
    assert check_zero(dot(k,k),5) and check_zero(dot(r,r),5)
    ns=[[fmpq(str(z[2](a).get(i,0))) for i in I] for a in xs]
    for seed in range(30):
        T=stress(transverse(k,2*seed+1),transverse(r,2*seed+2))
        tr=trace(T);den=Series([q[i] for i in range(order,q.prec)])
        H=[[(-T[i][j]+int(D[i]==j)*tr/9)/den for j in I] for i in I]
        if any(ct(x) for row in H for x in row) and ct(project(T,ns[0])-project(T,ns[1])):break
    else:raise AssertionError('no nonzero fixture')
    assert all(check_zero(dot(row,p),order+1) for row in T)
    EH=einstein(p,H)
    for i in I:
        for j in I:assert check_zero(EH[i][j]+wf*T[i][j],order+1)
    actual=[project(T,n)[0] for n in ns];end=[project(EH,n)[order] for n in ns]
    assert actual==[-v for v in end] and actual[0]!=actual[1]
    # Independent polynomial evaluations on the truncated incoming momenta and metric.
    N=3*order+1
    mat=fmpq_mat([[a**b for b in range(N)] for a in range(N)])
    dual=fmpq_mat([[int(i==order)] for i in range(N)]);weights=mat.transpose().solve(dual)
    def at(a,z):return sum(z[i]*a**i for i in range(order+1))
    def score(a):
        hh=[[at(a,b) for b in row] for row in H]
        tt=einstein([at(a,b) for b in p],hh)
        return [project(tt,n) for n in ns]
    samples=[score(i) for i in range(N)]
    reconstructed=[sum(weights[i,0]*samples[i][a] for i in range(N)) for a in (0,1)]
    assert reconstructed==end
    pos=next((i,j) for i in I for j in I if ct(H[i][j]))
    return dict(mask=mask,leaves=inds,mass_order=order,mass_leading=str(q[order]),two_form_seeds=[2*seed+1,2*seed+2],
        pole_component=list(pos),propagator_leading=str(ct(H[pos[0]][pos[1]])),bare_CT=list(map(str,actual)),
        Euler_CT=list(map(str,end)),chart_difference=str(actual[0]-actual[1]),interpolation_nodes=list(range(N)),
        interpolation_weights=[str(weights[i,0]) for i in range(N)],reconstructed=list(map(str,reconstructed)),
        tensor_coefficients=121*(order+1),conservation_coefficients=11*(order+1))
def main():
    st=perf_counter();controls();ctx.cap=7
    _,h,x1,x2,_,slopes,_=upper_rows();i,s,t,G=slopes[0]
    z=waves(0,1,s,t,h);site=json.loads((ROOT/'A0020-neutral-recoil.json').read_bytes())['rows'][0]
    out=[run_case(mask,ordr,set(site['split']),z,G,site,(x1,x2)) for mask,ordr in [(35,1),(243,2)]]
    print(json.dumps(dict(slope=i,channel_cases=out,seconds=perf_counter()-st),indent=2))
if __name__=='__main__':main()
