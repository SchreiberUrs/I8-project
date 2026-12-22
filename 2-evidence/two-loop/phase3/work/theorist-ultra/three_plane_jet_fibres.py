"""SU(4) absolute and Spin(5) times Spin(3) angular internal factors on intrinsic three-plane horizontal jets."""
from three_plane_horizontal import *
from A0022_orthogonal import hroots
from A0020_spin_factors import dims,conjugate,char
from A0012_physical_spin11 import primitive,primes
from A0013_pole_dimensions import weights,sym
from itertools import combinations
from flint import nmod_mat
import numpy as np,random
def branching(s,mu,bb):
    def solve(p):
        rng=random.Random(8901+s);x=[];y=[]
        for k in range(len(bb)*2+6):
            e=[1,-1] if s%2==0 and k%2 else ([1] if s%2 else [])
            while len(e)<s:
                t=rng.randrange(2,p-1);e.extend([t,pow(t,-1,p)])
            h=hroots(e,10+s,p);x.append([schur(b,h,True,p) for b in bb]);y.append([schur(v,h,False,p) for v in mu])
        X=nmod_mat(x,p);Y=nmod_mat(y,p);rr,r=X.transpose().rref();assert r==len(bb)
        pi=[next(j for j in range(rr.ncols()) if rr[i,j]) for i in range(r)]
        T=nmod_mat([x[i] for i in pi],p).solve(nmod_mat([y[i] for i in pi],p));assert X*T==Y
        return np.array(T.tolist(),np.int64).T
    x=solve(1000000007);assert np.array_equal(x%1000003,solve(1000003))
    h=hroots([1]*s,10+s,1000000007);bd=np.array([schur(b,h,True,0) for b in bb],np.int64)
    assert np.array_equal(x@bd,[dims(g,s) for g in mu]);return x
def weyl(group,mu,nu,N,p):
    rt=np.array([pow(primitive(N,p),j,p) for j in range(N)],np.int64)
    if group==6:
        a=np.array(list(combinations(range((N+1)//2),3)),np.int64).T;x,y,z=a
        root=[2*(a[i]+sg*a[j]) for i in range(3) for j in range(i) for sg in (-1,1)]
        u=np.stack([sg*x+v*y+w*z for sg,v,w in product((-1,1),repeat=3)])
        vec=np.stack([2*v for v in (x,-x,y,-y,z,-z)])
        den=pow(N**3,-1,p);mult=1+(x!=0).astype(np.int64)
    else:
        a=np.array(list(combinations(range(1,(N+1)//2),2)),np.int64).T;x,y=a
        root=[2*x,2*y,x+y,x-y];u=np.stack([x,-x,y,-y]*2);vec=np.stack([0*x,x+y,x-y,y-x,-x-y])
        den=pow(N*N,-1,p);mult=1
    k=len(x);density=np.ones(k,np.int64)
    for t in root:density=density*(1-rt[t%N])%p*(1-rt[-t%N])%p
    density=density*mult%p*den%p
    fn=char(np.vstack((weights(rt[u%N],8,p),np.full((1,k),p,np.int64))))
    h=char(np.vstack((sym(rt[vec%N],max((g[0]+len(g) for g in nu if g),default=0),p),np.full((1,k),p,np.int64))))
    A=np.stack([fn(v)*density%p for v in mu]);B=np.stack([h(v) for v in nu])
    assert k*(p-1)**2<2**62
    return (A@B.T)%p
def integers(group,mu,nu):
    bd=max(dims(conjugate(m),8) for m in mu)*max(dims(a,group) for a in nu)
    Q=1;R=np.zeros((len(mu),len(nu)),object);ps=[]
    for p in primes(53):
        v=weyl(group,mu,nu,53,p);R+=Q*((v.astype(object)-R)*pow(Q,-1,p)%p);Q*=p;ps.append(p)
        if Q>bd:break
    assert max(R.flat)<=bd
    p=next(primes(59));assert np.array_equal(R%p,weyl(group,mu,nu,59,p))
    assert max(R.flat)<10**8
    return R.astype(np.int64)
def run(save):
    src=ROOT/'three-plane-horizontal.json';old=ref/'A0022-orthogonal.json';real=json.loads(old.read_bytes())['rows']
    allr=json.loads(src.read_bytes())['rows'];out=[]
    for raw in allr:
        n=raw['n'];s=n-4;capj=12*s//(s+3)
        drows=[v for v in raw['nonzero'] if sum(v[0])<=capj]
        nu=sorted({tuple(v[0]) for v in drows});bb=sorted(b for b in partitions_box(s,8) if sum(b)<=4*s and not sum(b)%2 and len(b)+sum(i>=2 for i in b)<=s)
        mu=sorted(v for v in partitions_box(s,8) if sum(v)<=4*s and not sum(v)%2)
        M=branching(s,mu,bb)
        ai=[k for k,g in enumerate(mu) if sum(g)==4*s];A=integers(6,[mu[k] for k in ai],nu)
        abscoef=M[ai].T@A
        olddim={tuple(b):d for b,d,c in real[str(n)]['fibre_branches']}
        assert list(abscoef[:,nu.index(())])==[olddim.get(b,0) for b in bb]
        F=integers(5,mu,nu);arr=[]
        for ell in range(0,2*s+1):
            k=4*s-2*ell
            t=np.array([int(sum(g)==k)-int(sum(g)==k-2) for g in mu],np.int64)
            v=M.T@(t[:,None]*F);assert v.min()>=0
            arr.append(v)
        rows=[]
        for shape,b,L,unused,ar in drows:
            if tuple(b) not in bb:continue
            ib=bb.index(tuple(b));iv=nu.index(tuple(shape));aa=int(abscoef[ib,iv]);ang=[int(arr[q][ib,iv]) if q<len(arr) else 0 for q in (2,4,6,8,10)]
            if aa or any(ang):rows.append([shape,b,L,aa,ang])
        aggregate=[sum(L*v for sh,b,L,v,g in rows if sum(sh)==j) for j in range(capj+1)]
        projected=[sum(L*sum(g) for sh,b,L,v,g in rows if sum(sh)==j) for j in range(capj+1)]
        out.append(dict(n=n,positive_order_limit=capj,rows=rows,absolute_by_order=aggregate,projected_by_order=projected));print(n,len(rows),aggregate,projected,flush=True)
    z=dict(input_sha256={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),src,old,ROOT/'horizontal-balanced-curves.json',ref/'A0020_spin_factors.py')},rows=out)
    if save:(ROOT/'three-plane-jet-fibres.json').write_text(json.dumps(z,separators=(',',':'))+'\n',encoding='ascii')
if __name__=='__main__':run('--save' in sys.argv)
