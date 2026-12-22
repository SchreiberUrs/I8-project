"""Recover bottom physical polarizations of one cut from one component and a Pfaffian."""
from fractions import Fraction as F
from functools import lru_cache
from hashlib import sha256
from itertools import combinations,product
from pathlib import Path
import bottom_supercut as b
import central_torsion as ct

HERE=Path(__file__).resolve().parent
PINS={"bottom_supercut.py":"8ebd689609d3272465c77dcc3a0466057ac08716ca902e9e3e42bcf21946901b",
      "central_torsion.py":"51d7f7c79cb1edaa13198c4372910cd55913d45d4904333a50bd83431419ad71"}
order=tuple(range(5))
point=(1,2,3,4,5,6)
seed=(1,2,3,4,0)
left=(2,3,4)
right=(1,2,3)


def constraints(p,inds,q):
    u=[]
    for i in inds:
        v=[0]*11
        v[i]+=p[0]; v[5]-=p[ct.r.dual(i)]
        u.append(v)
    def slash(v,x):
        return [sum(z[j]*t for j,t in enumerate(x) if t) for z in zip(*b.slash_columns(v))]
    rows=[]
    for i,j in combinations(range(3),2):
        rows.extend(slash(u[i],slash(u[j],q)))
    return tuple(rows)


def external(rows,mom,J,I):
    ker=b.c.columns_basis([constraints(mom[0],J,z[:32])+constraints(mom[-1],I,z[-32:])
                           for z in rows],True)
    ext=b.c.columns_basis(b.c.lin([r[32:-32] for r in rows],v) for v in ker)
    assert len(ext)==15
    return ext


def pairs(i):
    return list(combinations((j for j in order if j!=i),2))


@lru_cache(maxsize=None)
def action(i,uv,odd,a):
    eta=2**uv[0]+2**uv[1]
    if not odd:
        T=tuple(j for j in order if j not in (i,a))
        if not set(uv)<=set(T): return None,0
        w=next(j for j in T if j not in uv)
        return w,-(-1)**T.index(w)
    # With i from delta C removed: -1/4 times beta(eta,gamma_[jk] e_i) dx^j dx^k x.
    jk=tuple(j for j in order if j not in (i,*uv))
    if a in jk: return None,0
    spin=dict(ct.r.blade(jk,2**i))
    sg=ct.beta({eta:1},spin)*ct.b.wedge(jk+(a,))[1]
    out=next(j for j in order if j not in (i,*jk,a))
    return out,F(-sg,4)


def fock(ext):
    creators=[]; annihilators=[]; norms=[]; maps=[]
    for i,a in enumerate(seed):
        pr=pairs(i); T=tuple(j for j in order if j not in (i,a))
        cs=list(combinations(T,2)); states={}
        for uv in cs:
            du=tuple(j for j in order if j not in (i,*uv))
            creators.append(6*i+pr.index(uv)); annihilators.append(6*i+pr.index(du))
            o,sg=action(i,uv,False,a)
            back,val=action(i,du,True,o)
            assert back==a and val
            norms.append(sg*val)
        for k in range(4):
            for ids in combinations(range(3),k):
                st=a; val=1; odd=False
                for j in reversed(ids):
                    st,v=action(i,cs[j],odd,st)
                    val*=v; odd=not odd
                assert val and (odd,st) not in states
                states[odd,st]=(sum(1<<(3*i+j) for j in ids),val)
        maps.append(states)
    mat=[[F(z[k]) for k in creators]+[F(z[k])*u for k,u in zip(annihilators,norms)]
         for z in ext]
    for j in range(15):
        k=next(i for i in range(j,15) if mat[i][j])
        mat[j],mat[k]=mat[k],mat[j]
        mat[j]=[x/mat[j][j] for x in mat[j]]
        for i in range(15):
            if i!=j and mat[i][j]:
                c=mat[i][j]
                mat[i]=[x-c*y for x,y in zip(mat[i],mat[j])]
    P=[[-v for v in row[15:]] for row in mat]
    assert all(P[i][j]==-P[j][i] for i in range(15) for j in range(15))
    @lru_cache(maxsize=None)
    def pf(mask):
        if not mask: return F(1)
        if mask.bit_count()%2: return F(0)
        I=[i for i in range(15) if (1<<i)&mask]
        a=I[0]
        return sum((-1)**j*P[a][w]*pf(mask^(1<<a)^(1<<w))
                   for j,w in enumerate(I[1:]) if P[a][w])
    def coord(states):
        mask=0; val=1
        for i,s in enumerate(states):
            u,c=maps[i][s]; mask+=u; val*=c
        return pf(mask)/val
    return coord


def bosonic(axes):
    rs=ct.r; bc=ct.bc; B=ct.b
    # Direct degree-one coefficient. Both upper triples are transverse to this order.
    forms=rs.forms_for(axes)
    z=B.chain(order,forms,point,B.wedge(right)[0])
    read=B.lowered(B.wedge(left)[0])[0]
    return -F(sum(v for (k,s),v in z.items() if k==read),6**5*sum(point)**4)


def coordinates():
    _,relation=b.analyze(order,point,1)
    mom=b.geometry(order,point,1)
    return fock(external(relation,mom,left,right))


if __name__=="__main__":
    for name,h in PINS.items(): assert sha256((HERE/name).read_bytes()).hexdigest()==h
    coord=coordinates(); unit=bosonic(seed); assert unit==F(160,21609)
    total=nz=0
    examples=[]
    for z in product(*(tuple(a for a in order if a!=i) for i in order)):
        value=unit*coord(tuple((False,a) for a in z))
        direct=bosonic(z)
        assert value==direct,(z,value,direct)
        total+=1; nz+=bool(value)
        if value and len(examples)<8: examples.append((z,value))
    print("normalization",unit,"pure-form comparisons",total,"nonzero",nz,"examples",examples,flush=True)
    for k in (0,2,4):
        count=0
        for marked in combinations(order,k):
            for z in product(*(tuple(a for a in order if a!=i) for i in order)):
                count+=bool(coord(tuple((i in marked,a) for i,a in enumerate(z))))
        print("fermion number",k,"nonzero physical coordinates",count,flush=True)

