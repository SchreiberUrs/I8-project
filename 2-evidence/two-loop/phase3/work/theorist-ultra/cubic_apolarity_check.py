"""Check each reconstructed Fock tensor as a matrix coefficient at three independent general-linear matrices."""
from cubic_label_apolarity import *
from math import gcd
def run(p,seed,save):
    src=ROOT/'gale-cubic-labels.json';data=json.loads(src.read_bytes());F,w,g=fixture(p,seed);rgen=Random(seed^44791);points=[]
    for rep in range(3):
        A=np.array([[rgen.randrange(-13,14) for j in range(5)] for i in range(5)],np.int64)%p
        assert nmod_mat(A.tolist(),p).det();points.append(A)
    results=[];columns=defaultdict(list)
    for row in [v for v in data['rows'] if v['n']==9 and v['mu'][0]==6]:
        shape=tuple(t-2 for t in row['mu'] if t>2);fn=grid(row,p,F,w);items=[]
        for b in (0,2,4):
            for h in highest(shape,b,p):
                v=apolar(h,fn,p);items.append((b,h,v,[]));columns[b].append(contraction(v,g,p))
        for mat in points:
            V=np.vstack((F[:2],mat[:,:len(shape)].T@F[2:]%p))
            Q=np.stack([V[i]*V[j]%p for i,j in row['quadratics']])
            expected=sum(c*int(nmod_mat(np.vstack((Q[a],Q[b]*w%p)).tolist(),p).det()) for a,b,c in row['terms'])%p
            assert expected
            @cache
            def sub(i,j):
                I=[k for k in range(5) if i>>k&1];J=[k for k in range(5) if j>>k&1]
                if len(I)!=len(J):return 0
                return int(nmod_mat(mat[np.ix_(J,I)].tolist(),p).det()) if I else 1
            for b,h,v,checks in items:
                val=0
                for m,c in h.items():
                    I=[(m>>(5*f))&31 for f in range(4)]
                    for n,d in v.items():
                        val+=c*d*prod(sub(t,(n>>(5*f))&31) for f,t in enumerate(I))
                checks.append(val*pow(expected,-1,p)%p)
        for b,h,v,checks in items:
            assert len(set(checks))==1 and checks[0]
            results.append([shape,b,checks]);print(shape,b,checks,flush=True)
    minors0=[]
    for b,cs in sorted(columns.items()):
        keys=sorted(set().union(*(v.keys() for v in cs)));pick=[];M=[]
        for k in keys:
            cand=[v.get(k,0) for v in cs]
            if nmod_mat(M+[cand],p).rank()>len(M):pick.append(k);M.append(cand)
            if len(M)==len(cs):break
        det=int(nmod_mat(M,p).det());assert det
        minors0.append(dict(b=b,exterior_masks=pick,matrix=M,determinant=det));print(b,pick,det,flush=True)
    z=dict(prime=p,seed=seed,input_sha256={a.name:sha256(a.read_bytes()).hexdigest() for a in (Path(__file__),ROOT/'cubic_label_apolarity.py',src,ROOT/f'cubic-label-apolarity-{p}-{seed}.json')},matrix_coefficient_ratios=results,rank_minors=minors0)
    if save:(ROOT/f'cubic-apolarity-check-{p}-{seed}.json').write_text(json.dumps(z,separators=(',',':'))+'\n',encoding='ascii')
if __name__=='__main__':run(int(sys.argv[1]),int(sys.argv[2]),'--save' in sys.argv)
