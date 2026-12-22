"""Interpolate the untwisted crossed cubic label and pair its coefficients with the residual exterior representation."""
from gale_cubic_labels import ROOT,np,nmod_mat,sha256,Path,json
from itertools import product,combinations,permutations
from functools import cache
from collections import defaultdict,Counter
from math import factorial,prod
from random import Random
import subprocess,struct,sys
def compositions(d,n):
    if n==1:return [(d,)]
    return [(i,)+q for i in range(d+1) for q in compositions(d-i,n-1)]
def fixture(p,seed):
    rng=Random(seed);sg=np.array([1]*5+[-1]*4,np.int64);axis=np.eye(9,dtype=np.int64);axis[0,5]=axis[1,6]=1
    F=axis[[0,1,2,3,4,7,8]]
    for r in range(135):
        i,j=rng.sample(range(9),2);a,b=rng.randrange(1,6),rng.randrange(7,17);z=int(sg[i]*sg[j]);d=pow(b*b+z*a*a,-1,p)
        c=(b*b-z*a*a)*d%p;s=2*a*b*d%p;x,y=F[:,i].copy(),F[:,j].copy()
        F[:,i]=(c*x+s*y)%p;F[:,j]=(-z*s*x+c*y)%p
    g=[1,1,1,-1,-1];assert np.array_equal((F*sg)@F.T%p,np.diag([0,0]+g)%p)
    a,b=F[:2];G=(a[:,None]*b[None,:]-b[:,None]*a[None,:])%p;G=(G*G%p)*sg[:,None]*sg[None,:]%p
    assert all(int(G[np.ix_(t,t)].sum())%p for k in range(2,8) for t in combinations(range(9),k))
    Y=np.array([[rng.randrange(-50,51) for i in range(8)] for j in range(4)],np.int64);Y=np.hstack((Y,-Y.sum(axis=1)[:,None]))
    W=np.stack((np.ones(9,dtype=np.int64),a*a*sg%p,a*b*sg%p,b*b*sg%p,*Y))
    w=np.array([(-1)**j*int(nmod_mat(np.delete(W,j,axis=1).tolist(),p).det()) for j in range(9)],np.int64)%p
    assert any(w);return F,w,tuple(g)
def grid(row,p,F,w):
    shape=tuple(a-2 for a in row['mu'] if a>2);spaces=[compositions(d,5) for d in shape]
    bits=[np.array(sp,np.int64)@F[2:]%p for sp in spaces];dims=tuple(len(s) for s in spaces);h=len(shape)
    arrays=np.stack([v.reshape((1,)*j+(v.shape[0],)+(1,)*(h-j-1)+(9,))+np.zeros(dims+(1,),np.int64) for j,v in enumerate(bits)],axis=-2).reshape(-1,h,9)
    def integer(v):return np.array(v,dtype='<i4').tobytes()
    terms=[[*a,b,c%p] for a,b,c in row['terms']]
    blob=integer([p,h,len(terms),len(arrays)])+integer(terms)+integer(F[:2])+integer(w)+integer(arrays)
    z=subprocess.run([str(ROOT/'CubicLabelGrid.exe')],input=blob,capture_output=True,cwd=ROOT,check=True)
    result=np.frombuffer(z.stdout,dtype='<i4');assert result[0]==len(arrays);coef=result[1:].reshape(dims).astype(np.int64)
    # Independent minors on generic grid nodes, using explicit cofactors on the eight-leg determinant.
    for ix in (len(arrays)//3+1,2*len(arrays)//3+2,len(arrays)//7):
        V=np.vstack((F[:2],arrays[ix]));Q=np.stack([V[i]*V[j]%p for i,j in row['quadratics']]);check=0
        for a,b,c in row['terms']:
            D=Q[a]
            for i in range(9):check+=c*(-1)**i*int(w[i])*int(Q[b,i])*int(nmod_mat(np.delete(D,i,axis=1).tolist(),p).det())
        assert check%p==result[1+ix]
    for j,sp in enumerate(spaces):
        mat=nmod_mat([[prod(pow(x,y,p) for x,y in zip(a,b))%p for b in sp] for a in sp],p)
        inv=np.array(mat.inv().tolist(),np.int64);v=np.moveaxis(coef,j,0);r=(inv@v.reshape(len(sp),-1)%p).reshape(v.shape);coef=np.moveaxis(r,0,j)
    fac=[[prod(factorial(u) for u in a) for a in s] for s in spaces]
    # Powers are encoded as four-bit digits at (initial row, final orbital).
    functions={}
    for ii in product(*[range(d) for d in dims]):
        k=sum(n<<(4*(5*j+t)) for j,x in enumerate(ii) for t,n in enumerate(spaces[j][x]))
        functions[k]=int(coef[ii])*prod(fac[j][x] for j,x in enumerate(ii))%p
    assert any(functions.values());return functions
def sig(seq):return (-1)**sum(y>x for i,x in enumerate(seq) for y in seq[:i])
def lift(m,i,j):
    if not (m>>i&1) or m>>j&1:return None
    return m^(1<<i)^(1<<j),(-1)**((m&((1<<max(i,j))-(1<<(min(i,j)+1)))).bit_count())
def highest(shape,b,p):
    states=[]
    parts=[[sum(1<<(i+5*f) for f in z) for z in combinations(range(4),k)] for i,k in enumerate(shape)]
    for block in product(*parts):
        m=sum(block);n=[((m>>(5*f))&31).bit_count() for f in range(4)]
        if n[0]+n[1]!=4 or n[0]+n[2]-n[1]-n[3]!=b:continue
        states.append(m)
    eq=defaultdict(Counter)
    for i,m in enumerate(states):
        for op,pairs in [(j,[(j+1+5*f,j+5*f) for f in range(4)]) for j in range(len(shape)-1)]+[('a',[(10+j,j) for j in range(10)]),('b',[(5+j,j) for j in range(5)]+[(15+j,10+j) for j in range(5)])]:
            for a,c in pairs:
                v=lift(m,a,c)
                if v:eq[op,v[0]][i]+=v[1]
    if not states:return []
    if not eq:return [{m:1} for m in states]
    A=nmod_mat([[v[i] for i in range(len(states))] for v in eq.values()],p);K,d=A.nullspace()
    return [{m:int(K[i,j]) for i,m in enumerate(states) if K[i,j]} for j in range(d)]
@cache
def minors(I,J):
    ii=[j for j in range(5) if I>>j&1];jj=[j for j in range(5) if J>>j&1]
    assert len(ii)==len(jj)
    return tuple((sum(1<<(4*(5*r+t)) for r,t in zip(ii,perm)),sig(perm)) for perm in permutations(jj))
def apolar(h,fn,p):
    out=Counter()
    for m,coef in h.items():
        types=[(m>>(5*j))&31 for j in range(4)];ends=[[sum(1<<i for i in t) for t in combinations(range(5),q.bit_count())] for q in types]
        for masks in product(*ends):
            term=0
            for polys in product(*(minors(a,b) for a,b in zip(types,masks))):
                key=sum(k for k,c in polys);term+=fn[key]*prod(c for k,c in polys)
            if term:out[sum(t<<(5*j) for j,t in enumerate(masks))]+=term*coef
    return {k:v%p for k,v in out.items() if v%p}
def contraction(v,g,p):
    w=Counter()
    for m,c in v.items():
        for i,gi in enumerate(g):
            a,b=i,i+5
            if m>>a&1 and m>>b&1:
                sg=(-1)**((m&((1<<b)-(1<<(a+1)))).bit_count());w[m^(1<<a)^(1<<b)]+=c*gi*sg
    return {k:v%p for k,v in w.items() if v%p}
def run(p,seed,save):
    src=ROOT/'gale-cubic-labels.json';rows=json.loads(src.read_bytes())['rows'];data=[];F,w,g=fixture(p,seed);cols=defaultdict(list)
    for row in [v for v in rows if v['n']==9 and v['mu'][0]==6]:
        shape=tuple(t-2 for t in row['mu'] if t>2);fn=grid(row,p,F,w);print('label',shape,len(fn),flush=True)
        for b in (0,2,4):
            for h in highest(shape,b,p):
                v=apolar(h,fn,p);assert v;z=contraction(v,g,p);cols[b].append(z)
                name=(shape,b);data.append(dict(shape=shape,b=b,highest=list(h.items()),evaluated=len(v),contracted=len(z),sample=list(z.items())[:3]))
                print(name,len(h),len(v),len(z),flush=True)
    rank=[]
    for b,C in cols.items():
        keys=sorted(set().union(*(d.keys() for d in C)))
        r=int(nmod_mat([[d.get(k,0) for d in C] for k in keys],p).rank()) if keys else 0
        rank.append([b,len(C),r]);print('joint',b,len(C),r,flush=True)
    z=dict(prime=p,seed=seed,input_sha256={a.name:sha256(a.read_bytes()).hexdigest() for a in (Path(__file__),src,ROOT/'CubicLabelGrid.cs',ROOT/'CubicLabelGrid.exe')},rows=data,ranks=rank)
    if save:(ROOT/f'cubic-label-apolarity-{p}-{seed}.json').write_text(json.dumps(z,separators=(',',':'))+'\n',encoding='ascii')
if __name__=='__main__':run(int(sys.argv[1]),int(sys.argv[2]),'--save' in sys.argv)
