"""Single-label regularity on the three det(flavour)^2 sections after full volume is removed."""
from B6_two_origin_orders import W,json,np,table,flags,SG,KEEP,PS,pivadd,P
from B6_one_origin_complete import Hook,raw_int
from B5_soft_hard_section_replay import mult
from flint import fmpz_mat
from itertools import combinations,permutations
from pathlib import Path
from hashlib import sha256
import random
def make(n):
    ps=list(permutations(range(n)));pairs=list(combinations(range(n),2))
    tab=np.array([[pairs.index(tuple(sorted((p[i],p[j])))) for p in ps] for i,j in pairs])
    sg=np.array([[1 if p[i]<p[j] else -1 for p in ps] for i,j in pairs]);sign=np.array([(-1)**sum(i>j for h,i in enumerate(p) for j in p[h+1:]) for p in ps])
    def at(z,ws):
        masses=np.array([int(z[0,i]*z[1,j]-z[1,i]*z[0,j]) for i,j in pairs])
        f=masses[tab]*sg;a=np.broadcast_to(sign,(len(ws),len(ps))).copy().astype(object)
        cols=np.array(ws)
        for j in range(6):a*=f[cols[:,j]]
        return [int(x) for x in a.sum(axis=1)]
    return pairs,at
def flags0(n,s):
    rng=np.random.default_rng(61199+s);z=np.zeros((2,n),np.int64)
    z[:,:-1]=rng.integers(-3,4,(2,n-1));z[:,-1]=-z[:,:-1].sum(axis=1)
    return z
def pick(n):
    pairs,at=make(n);rng=random.Random(92661+n);d=mult(n,(6,6));assert d in (3,4)
    probes=[flags0(n,s) for s in range(24)];cols=[];ws=[];pivot={}
    for _ in range(2000):
        w=sorted(rng.choices(range(len(pairs)),k=6))
        row=[at(z,[w])[0] for z in probes]
        if pivadd(pivot,np.array([v%P for v in row])) is not None:
            cols.append(row);ws.append(w)
        if len(ws)==d:break
    assert len(ws)==d
    ids=list(pivot);det=int(fmpz_mat([[v[i] for i in ids] for v in cols]).det())
    assert det
    return ws,ids,det,at
def run():
    w6,ii,da,a6=pick(6);w5,jj,db,a5=pick(5)
    rows=[]
    for j in jj:
        z=flags0(5,j);rows.append(a6(np.column_stack((z,np.zeros(2,np.int64))),w6))
    m=fmpz_mat(rows);k,n=m.nullspace()
    from B6_one_origin_exact_orders import primitive
    basis=[primitive([k[i,j] for i in range(3)]) for j in range(n)]
    data=dict(six_hard_words=w6,six_samples=ii,six_determinant=str(da),five_hard_words=w5,five_samples=jj,five_determinant=str(db),
              restriction=rows,rank=m.rank(),regular_dimension=n,regular_coefficients=basis,inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in (W/'B6-one-origin-replacement-6.json',Path(__file__))})
    (W/'B6-det2-regular.json').write_text(json.dumps(data,indent=1)+'\n')
    print('det2 single-label restriction',rows,m.rank(),basis,flush=True)
if __name__=='__main__':run()

