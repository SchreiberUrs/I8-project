"""Literal exterior highest vectors, disconnected normalizer and a full four-plane first-height fixture."""
from B9_sextic_transverse import *
from B4_six_spherical import ROOT
from verify_six_wave_lift import exact_kernel,constraints,combine
from B9_compact_six import rank
from B8_nine_plane_d9 import PACK
from flint import fmpq_mat
from random import Random
from math import prod

def mask(t):return sum(1<<i for i in t)
def sign(t):return (-1)**sum(x>y for k,x in enumerate(t) for y in t[k+1:])
def terms(i,j,c):
    return [(c,((True,r+i),(False,r+j))) for r in (0,4,8,12)]
def tw(m):
    seq=[];d=1
    for j in range(16):
        if m>>j&1:
            u=j%8
            seq.append(j+(4 if u<4 else -4))
            if u>=4:d=-d
    return mask(seq),sign(seq)*d
def classify(a,b):
    gens=[[(1,((True,i),(False,8+i))) for i in range(8)],
          terms(0,1,1)+terms(2,3,-1),terms(1,2,1)]
    ms=[]
    for u in combinations(range(8),a):
        for p in combinations(range(8),b):
            k=u+p
            pop=lambda i:sum(j%4==i for j in k)
            if sum(j<4 for j in k)*2!=a+b or (pop(0)-pop(3),pop(1)-pop(2))!=(1,1):continue
            ms.append(mask(u)|(mask(p)<<8))
    coeff=constraints(gens,[{u:1} for u in ms])
    base=exact_kernel(coeff,len(ms))
    vs=[{ms[i]:v for i,v in vec.items()} for vec in base];assert len(vs)==9
    projected=[]
    for v in vs:
        c=Counter(v)
        for m,x in v.items():
            n,s=tw(m);c[n]-=s*x
        projected.append({m:x for m,x in c.items() if x})
    rk,piv=rank(projected);assert rk==6
    select=[]
    for v in projected:
        r,_=rank(select+[v])
        if r>len(select):select.append(v)
    assert len(select)==6
    M=fmpq_mat([[str(v.get(m,0)) for m in piv] for v in select]);assert M.det()
    return dict(charged_reflection_eigenvalue=-1,prior_dim=len(vs),final_dim=rk,masks=piv,
                pivot_det=str(M.det()),vectors=[{str(m):str(z) for m,z in v.items()} for v in select])
def ambient_vector(a,b):
    fs=list(product((-1,1),repeat=3))
    def ex(k):
        return Counter(tuple(sum(x[i] for x in w) for i in range(3)) for w in combinations(fs,k))
    def cv(a,b):
        z=Counter()
        for u,c in a.items():
            for v,d in b.items():z[tuple(x+y for x,y in zip(u,v))]+=c*d
        return z
    z=cv(ex(a),ex(b));z.subtract(cv(ex(a+1),ex(b-1)))
    tot=0
    for p in permutations(range(3)):
        for ss in product((-1,1),repeat=3):
            r=(5,3,1);hg=(2,0,0)
            t=tuple(hg[i]+r[i]-ss[i]*r[p[i]] for i in range(3))
            tot+=sign(p)*prod(ss)*z[t]
    return tot
def kinematics():
    rng=Random(61977);Z=[[rng.randint(-5,5) for _ in range(6)] for _ in range(4)]
    assert fmpq_mat(Z).rank()==4
    def minor(sub):return int(fmpq_mat([[v[i] for i in sub] for v in Z[:len(sub)]]).det())
    ds={k:minor(k) for m in (2,3,4) for k in combinations(range(6),m)}
    A=json.loads((ROOT/'five-final-injection.json').read_bytes())
    tabs={}
    for rec in A['records']:
        if rec['j']!=1:continue
        q=3 if rec['a']==4 else 4
        tab=rec['tableaux'][0]
        value=0
        for perm in permutations(range(6)):
            w=sign(perm)**(q+1)
            for col in tab:
                t=[perm[k] for k in col];w*=sign(t)*ds[tuple(sorted(t))]
            value+=w
        assert value
        tabs[q]={'tableau':tab,'value':str(value)}
    P=fmpq_mat(Z);R,k=P.rref()
    piv=[next(j for j in range(6) if R[i,j]) for i in range(k)]
    free=[j for j in range(6) if j not in piv]
    lam=[[0]*6 for _ in free]
    for r,j in enumerate(free):
        lam[r][j]=1
        for i,g in enumerate(piv):lam[r][g]=-R[i,j]
    mom=[[lam[i][s]*Z[t][s] for i in range(2) for t in range(2)] for s in range(6)]
    assert all(sum(v)==0 for v in zip(*mom)) and fmpq_mat(mom).rank()==4
    c=next(tuple(int(j==i)-int(j==5) for j in range(6)) for i in range(5)
           if fmpq_mat([v+[int(j==i)-int(j==5)] for j,v in enumerate(mom)]).rank()==5)
    det=fmpq_mat([v+[c[i]] for i,v in enumerate(mom[:5])]).det();assert det
    return dict(Z=Z,order_one_polynomials=tabs,normal_recoil=c,five_volume_prime=str(det))
def main():
    sub={};am=[]
    for a,b in ((4,2),(6,4)):
        sub[f'{a},{b}']=classify(a,b);am.append(ambient_vector(a,b))
    q=kinematics();o=W/'B9-sextic-transverse-recheck.json'
    o.write_text(json.dumps(dict(fibres=sub,ambient_vector_multiplicities=am,geometry=q,
        inputs={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),
        W/'B9-sextic-transverse.json',ROOT/'five-final-injection.json',S/'verify_six_wave_lift.py')}),
        separators=(',',':'))+'\n',encoding='utf-8')
    print([(k,v['masks'],v['pivot_det']) for k,v in sub.items()],am,q,hashlib.sha256(o.read_bytes()).hexdigest())
if __name__=='__main__':
    main()
