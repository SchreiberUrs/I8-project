"""Independently sew a physical and commuting FP short bubble on the actual
screened CS long path and evaluate the fully signed FP graph period."""
from A0012_actual_cs_period import *
from A0012_unmarked_sunset import gamma4,slash,tracepair
from A0012_pauli_metric_split import pmat,rawN
from A0012_actual_fp import fm
def op(v):
    t=sparse(v);rows=[];cols=[];vals=[]
    for j,m in enumerate(M3):
        y=exterior(vec(v),interior(t,{m:1}))
        for k,w in y.items():rows.append(IX3[k]);cols.append(j);vals.append(w)
    return csr(rows,cols,vals,(165,165))
def direct(row,o,a,path,q,k):
    H,V,P=chart();fs,_=vp.load_public();A=8+o;S=9-o;bs,ph,_=sector(P,H,V,o,a)
    pol=[to_int(form(H[i],tuple(fs[row][2][i])+(0,))[1][1]) for i in range(8)]+[None,None]
    pol[A]=to_int(bs);pol[S]=to_int(ph['C'])
    M=zm(free()[0]);p=q;factor=Q(1)
    for i in path:
        u,w=to_int(sparse(p));kk=tuple(u.get(j,0) for j in range(11))
        u,w2=to_int(sparse(P[i]));v=tuple(u.get(j,0) for j in range(11))
        D=free()[0]@rawCS(pol[i][0],kk,v)
        M=zmul(zm(D),M);p=add(p,P[i]);factor*=w*w2*pol[i][1]
    assert p==q
    l=add(q,scale(-1,k));sp=[fm(exterior(vec(q),{m:1})) for m in M3]
    rs=[pmat(exterior(vec(q),{m:1})) for m in M3];res=[]
    for T,N,L in ((sp,slash(k),slash(l)),(rs,rawN(k),rawN(l))):
        left=[v@N for v in T];right=[v@L for v in T];value=0
        for d,z in enumerate(M):
            if z is None:continue
            z=z.tocoo()
            value+=(2**20)**d*sum(int(u)*tracepair(left[i],right[j]) for i,j,u in zip(z.row,z.col,z.data) if u)
        res.append(value*factor)
    H,J,fac=vertices(row,o,a);v=tuple(q[:5]);L=zm(op(tuple(k[:5])+(0,)*6))
    for i in path:
        L=zmul(zm(mat(J[i],v)),L);v=add(v,H[i])
    upper=sum(int(x.diagonal().sum())*(2**20)**d for d,x in enumerate(L) if x is not None)
    common=-fac*SR.selfdot(q)*upper
    assert common and res==[-64*common,-6811776*common],(res,common)
    return dict(full_direct_FP=str(res[0]),full_direct_RS=str(res[1]),leading_weight_prediction=str(common))
def run():
    t=perf_counter();r=TRACK/'work'
    data=json.loads((r/'A0012-signed-cs-word-0.json').read_bytes());test=json.loads((r/'A0012-actual-cs.json').read_bytes())['examples'][0]
    row,o,a,path=test[:4];q=(2,-1,3,5,2,1,0,-1,2,3,1);k=(1,-2,4,2,1,-2,3,1,0,-1,-2)
    ctrl=direct(row,o,a,path,q,k);elapsed=perf_counter()-t
    raw=gzip.decompress((r/'A0012-signed-cs-poly-0.json.gz').read_bytes());assert hashlib.sha256(raw).hexdigest()==data['numerator_sha256']
    co={tuple(x):Q(y) for x,y in json.loads(raw)};den=lcm(*(v.denominator for v in co.values()))
    ring=fmpz_mpoly_ctx.get(('x0','x1','x2','x3','rad'));pol=ring.from_dict({k:int(v*den) for k,v in co.items()})
    states,g,d=geometry(path,ring);rs,n=integrated(pol,Q(1,den),states,g,d);assert rs==Q(data['normal_residue'])
    fp=rs*Q(64,6811776);return dict(physical_to_FP_stripped_factor=str(Q(64,6811776)),normal_projective_FP=str(fp),
       full_direct_control=ctrl,signed_products=1848,period_keys=n,
       independent_full_component_sew_seconds=elapsed,shared_period_seconds=perf_counter()-t-elapsed,
       scope='same ordinary physical long path, two cubic SUSY FP flux endpoints and two bare commuting ghost spinors. Exact normal period for every screened ten-field product combined. One directed virtual ghost cycle; loop/action factors separate.')
if __name__=='__main__':print(json.dumps(run(),indent=2))

