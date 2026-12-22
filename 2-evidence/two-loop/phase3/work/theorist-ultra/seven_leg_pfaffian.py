"""One 21-mode Pfaffian for all seven effective physical state slots."""
from fractions import Fraction as Q
from functools import lru_cache
from hashlib import sha256
from itertools import combinations,product
from math import gcd,lcm
from pathlib import Path
import bottom_pfaffian as pf

b,ct=pf.b,pf.ct
s,r,B=ct.s,ct.r,ct.b
U=(1,2,3,4)
pairs=tuple(combinations(U,2))
HERE=Path(__file__).resolve().parent
PIN="63e20aa0a27cf31d9a9ba630d91cc7516f639d753e79c04b881daf8a15612210"


def endpoint(p,den,q):
    # Effective charge parameter in Lambda U. Undo the null rotation fixing f0.
    qa={i:Q(v,den) for i,v in enumerate(q) if v}
    f0=Q(p[0],den)
    fq=ct.gamma({1<<5:1/f0},qa)
    # The extra multiple of f0 in the transverse boost vector kills slash(f0)q.
    delta={1<<i:Q(p[i],den) for i in range(5,11) if p[i]}
    transformed=s.add((1,qa),(-Q(1,2),ct.gamma(delta,fq)))
    projected={i-1:v/f0 for i,v in transformed.items() if i%2}
    return tuple(projected.get(m,0) for m in (0,2,4,8,16)),tuple(
        projected.get(2**i+2**j,0) for i,j in pairs)


def intcol(z):
    scale=lcm(*(Q(v).denominator for v in z))
    return tuple(int(v*scale) for v in z)


def reduced(order,point):
    _,R=b.analyze(order,point,1); mom=b.geometry(order,point,1)
    den=mom[0][-1]
    full=[]
    for row in R:
        L0,L2=endpoint(mom[0],den,row[:32]); R0,R2=endpoint(mom[-1],den,row[-32:])
        full.append(intcol(L0+R0+L2+row[32:-32]+R2))
    null=b.c.columns_basis([v[:10] for v in full],True)
    E=b.c.columns_basis(b.c.lin([v[10:] for v in full],a) for a in null)
    assert len(E)==21
    return E,Q(mom[0][0],den),Q(mom[-1][0],den)


@lru_cache(maxsize=None)
def upper(uv,odd,idx,a0,orientation):
    # upper form labelled by its omitted screen index, upper fermion by its vector
    eta=sum(1<<j for j in uv)
    if odd:
        if idx in uv: return None,0
        spin=dict(r.blade((5+uv[0],5+uv[1]),31))
        out=next(j for j in U if j not in (*uv,idx))
        return out,-Q(1,4)*ct.beta({eta:1},spin)*B.wedge(uv+(idx,))[1]
    T=tuple(j for j in U if j!=idx)
    if idx not in uv: return None,0
    j=next(i for i in uv if i!=idx)
    # T_v = -(1/4) gamma(i_v F) on this charge; F=orientation*a wedge C.
    Tj=tuple(i for i in T if i!=j)
    sig=B.wedge((0,)+Tj+uv)[1]
    return j,orientation*a0*Q((-1)**T.index(j)*sig,4)


def make(order,point,seed,JL,IR,with_matrix=False):
    relation,pa,pb=reduced(order,point)
    leaves=[("upper",None,next(i for i in U if i not in JL),pa,1)]
    leaves += [("lower",i,seed[i],None,None) for i in order]
    leaves += [("upper",None,next(i for i in U if i not in IR),pb,-1)]
    cs=[]; ds=[]; norms=[]; states=[]
    for leg,(kind,i,a,pp,orient) in enumerate(leaves):
        if kind=="upper":
            basis=pairs
            creators=[uv for uv in basis if a in uv]
            axes=U
            def act(uv,odd,state): return upper(uv,odd,state,pp,orient)
        else:
            axes=tuple(j for j in range(5) if j!=i)
            basis=tuple(combinations(axes,2))
            creators=[uv for uv in basis if a not in uv]
            def act(uv,odd,state): return pf.action(i,uv,odd,state)
        local={}
        for uv in creators:
            du=tuple(j for j in axes if j not in uv)
            cs.append(6*leg+basis.index(uv)); ds.append(6*leg+basis.index(du))
            o,x=act(uv,False,a); back,y=act(du,True,o)
            assert back==a and x*y
            norms.append(x*y)
        for mask in range(8):
            state=a; value=1; odd=False
            for j in (2,1,0):
                if mask&(1<<j):
                    state,x=act(creators[j],odd,state)
                    value*=x; odd=not odd
            assert value and (odd,state) not in local
            local[odd,state]=(mask<<(3*leg),value)
        states.append(local)
    n=len(cs)
    mat=[[Q(v[j]) for j in cs]+[Q(v[j])*k for j,k in zip(ds,norms)] for v in relation]
    for j in range(n):
        avail=next((i for i in range(j,n) if mat[i][j]),None)
        if avail is None: raise ValueError("zero seed component")
        mat[j],mat[avail]=mat[avail],mat[j]
        m=mat[j][j]; mat[j]=[x/m for x in mat[j]]
        for i in range(n):
            if j!=i and mat[i][j]:
                c=mat[i][j]
                mat[i]=[x-c*y for x,y in zip(mat[i],mat[j])]
    P=[[-x for x in v[n:]] for v in mat]
    assert all(P[i][j]==-P[j][i] for i in range(n) for j in range(n))
    @lru_cache(maxsize=None)
    def pfaff(mask):
        if not mask: return Q(1)
        if mask.bit_count()%2: return Q(0)
        a=(mask&-mask).bit_length()-1
        rest=mask^(1<<a)
        total=Q(0); z=rest; sign=1
        while z:
            bit=z&-z; j=bit.bit_length()-1
            if P[a][j]: total+=sign*P[a][j]*pfaff(rest^bit)
            sign=-sign; z^=bit
        return total
    def coord(inputs):
        z=0; v=1
        for basis,key in zip(states,inputs):
            m,c=basis[key]; z+=m; v*=c
        return pfaff(z)/v
    return (coord,P,states) if with_matrix else coord


if __name__=="__main__":
    assert sha256((HERE/"bottom_pfaffian.py").read_bytes()).hexdigest()==PIN
    order,point,seed=pf.order,pf.point,pf.seed
    t=make(order,point,seed,pf.left,pf.right)
    amp=pf.bosonic(seed)
    check=nz=0
    for a in product(*(tuple(j for j in order if j!=i) for i in order)):
        ext=tuple((False,j) for j in a)
        forms=r.forms_for(a)
        for IR in combinations(U,3):
            right=(False,next(i for i in U if i not in IR))
            z=B.chain(order,forms,point,B.wedge(IR)[0])
            for JL in combinations(U,3):
                left=(False,next(i for i in U if i not in JL))
                read=B.lowered(B.wedge(JL)[0])[0]
                direct=-Q(sum(v for (k,cs),v in z.items() if k==read),6**5*sum(point)**4)
                fitted=amp*t((left,)+ext+(right,))
                assert fitted==direct,(a,JL,IR,fitted,direct)
                check+=1; nz+=bool(fitted)
    print("three-form tests on seven legs",check,"nonzero",nz,"seed",amp,flush=True)
