"""Little-spin tests on the divided weight-fifteen sextic at an individual soft spinor block."""
from B9_sextic_binary_normal import *
sys.path.insert(0,str(ROOT))
import five_soft_boundary as S5
import geometric_flag_basis as G
import geometric_trace_map as M
import geometric_radial_jet as J
import numpy as np
def add(v,w,scale=1):
    out=Counter(v)
    for m,z in w.items():out[m]+=scale*z
    return {m:x for m,x in out.items() if x}
def special_pol(r,data,d,p):
    u2,u4,x,y,areas,_=data
    h=r['a']-r['b'];tt=np.arange(h+1,dtype=np.int64)[:,None]
    w={2:[v[None,:] for v in u2],3:[(u[None,:]+tt*v[None,:])%p for u,v in zip(x,y)],4:[v[None,:] for v in u4]}
    mul=lambda a,b:J.series_product(a,b,d,p)
    area=[1]+[0]*d
    for _ in range(r['b']):area=mul(area,areas)
    t=tuple(map(tuple,r['tableaux'][0]));q=sum(map(len,t))//6
    phase=G.sg.copy() if (q+1)%2 else np.ones(720,dtype=np.int8)
    for z in t:phase*=G.signs[z]
    jets=[phase[None,:].astype(np.int64)]+[0]*d
    for z in t:jets=mul(jets,[v[:,G.maps[z]] for v in w[len(z)]])
    jj=mul(area,[v.sum(axis=1)%p for v in jets])
    return [[int(z) for z in M.vander(h,p)@a%p] for a in jj]
def mod(z,p):
    v=Q(z);return int(v.numerator)*pow(v.denominator,-1,p)%p
def main():
    P=W/'B9-sextic-three-normal.json';s=json.loads(P.read_bytes())
    src=json.loads((W/'B9-sextic-transverse-recheck.json').read_bytes())
    legs=[r for r in json.loads((ROOT/'five-final-injection.json').read_bytes())['records'] if r['j']==1]
    q0=omega()[1];E,F=row_ops(q0,0)
    E0=operator_on_vector(E,{0:1})
    K=operator_on_vector(F,E0)[0];F=[(v*Q(4,K),op) for v,op in F]
    def cas(x):
        z={m:(h:=(m&255).bit_count()-4)*(h+2)*a for m,a in x.items()}
        return add(z,operator_on_vector(F,operator_on_vector(E,x)),4)
    for x in ({0:1},{15:1},{255:1}):
        assert add(operator_on_vector(E,operator_on_vector(F,x)),operator_on_vector(F,operator_on_vector(E,x)),-1)=={
            m:((m&255).bit_count()-4)*c for m,c in x.items() if (m&255).bit_count()!=4}
    p=1009;D=3;pool=[]
    for k in ('4,2','6,4'):
        orig=[{int(i):Q(z) for i,z in m.items()} for m in src['fibres'][k]['vectors']]
        for co in s['extreme_tests'][k]['kernels']:
            v=combine({int(i):Q(x) for i,x in co.items()},orig)
            ws=[lower(vec0(v),j) for j in range(3)];levels=[]
            for d in range(D+1):
                ws=[add(cas(w),w,-d*(d+2)) for w in ws];levels.append(ws)
            pool.append(levels)
    from flint import nmod_mat
    total=[];seen=[]
    for seed in (932,933,934,935,936,937):
        try:data=S5.data(seed,p,D)
        except (AssertionError,ValueError):continue
        pol=[special_pol(r,data,D,p) for r in legs]
        ranks=[]
        for d in range(D+1):
            cols=[]
            for i,lev in enumerate(pool):
                out=Counter()
                for j,v in enumerate(lev[d]):
                    for m,t in v.items():out[m]=(out[m]+mod(t,p)*pol[i//3][d][j])%p
                cols.append(dict(out))
            total.extend([[(v.get(m,0)) for v in cols] for m in sorted(set().union(*(set(v) for v in cols)))])
            ranks.append(nmod_mat(total,p).rank() if total else 0)
        seen.append(dict(seed=seed,ranks=ranks,polynomials=pol))
    path=W/'B9-sextic-soft-order.json'
    path.write_text(json.dumps(dict(prime=p,used=seen,final_rank=seen[-1]['ranks'][-1],
        inputs={z.name:hashlib.sha256(z.read_bytes()).hexdigest() for z in (Path(__file__),P,
              W/'B9-sextic-transverse-recheck.json',ROOT/'five_soft_boundary.py',ROOT/'five-final-injection.json')}),
        separators=(',',':'))+'\n',encoding='utf-8')
    print([(v['seed'],v['ranks']) for v in seen],hashlib.sha256(path.read_bytes()).hexdigest())
if __name__=='__main__':
    main()
