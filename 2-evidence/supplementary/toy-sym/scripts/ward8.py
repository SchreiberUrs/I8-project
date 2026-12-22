"""Eight-point bosonic contact/exchange Ward test, exact integers/rationals.
Necessary zero components: all-plus and every MHV component of the pure F4 branch.
This is not the full 10D fermionic Ward matrix. No BI F8 coefficients enter extraction.
"""
from fractions import Fraction as Q
from itertools import combinations
from functools import lru_cache
from pathlib import Path
import random,json,time
import ward6
D=8
G=[[0]*D for _ in range(D)]
for i,j,v in [(0,3,1),(1,2,-1),(4,5,1),(6,7,1)]:G[i][j]=G[j][i]=v
MAP=[(3,1),(2,-1),(1,-1),(0,1),(5,1),(4,1),(7,1),(6,1)]
def lower(v):return tuple(s*v[j] for j,s in MAP)
def dot(a,b):return sum(x*y for x,y in zip(a,lower(b)))
def add(*vs):return tuple(map(sum,zip(*vs)))
def neg(v):return tuple(-x for x in v)
def outer(a,b):return (a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1],0,0,0,0)
def fm(p,e):
    pl,el=lower(p),lower(e)
    return tuple(tuple(p[i]*el[j]-e[i]*pl[j] for j in range(D)) for i in range(D))
def mm(a,b):
    cols=list(zip(*b))
    return tuple(tuple(sum(x*y for x,y in zip(row,col) if x and y) for col in cols) for row in a)
class Poly:
    def __init__(self,ws):self.fs=[fm(*w) for w in ws];self.n=len(ws)
    @lru_cache(None)
    def power(self,ids):
        if not ids:return tuple(tuple(int(i==j) for j in range(D)) for i in range(D))
        pieces=[mm(self.power(tuple(j for j in ids if j!=i)),self.fs[i]) for i in ids]
        return tuple(tuple(sum(p[i][j] for p in pieces) for j in range(D)) for i in range(D))
    @lru_cache(None)
    def trace(self,ids):
        if len(ids)%2:return 0
        a=self.power(ids);return sum(a[i][i] for i in range(D))
    @lru_cache(None)
    def mon(self,parts,ids):
        if not parts:return int(not ids)
        return sum(self.trace(c)*self.mon(parts[1:],tuple(i for i in ids if i not in c)) for c in combinations(ids,parts[0]))
    def vertex(self,terms):return sum(c*self.mon(parts,tuple(range(self.n))) for parts,c in terms)
    def current(self,p,terms):
        # Differentiate each trace factor, keeping all other trace factors.
        # k tr(F^(k-1) delta F) replaces the k cyclic positions.
        j=[0]*D; ids=tuple(range(self.n))
        for parts,coef in terms:
            for pos,k in enumerate(parts):
                rest=parts[:pos]+parts[pos+1:]
                for sub in combinations(ids,k-1):
                    weight=coef*k*self.mon(rest,tuple(i for i in ids if i not in sub))
                    if not weight:continue
                    a=self.power(sub)
                    # tr(A(p e_flat - e p_flat))=e_flat A p - p_flat A e.
                    ap=tuple(sum(a[i][j]*p[j] for j in range(D)) for i in range(D))
                    pap=tuple(sum(lower(p)[i]*a[i][j] for i in range(D)) for j in range(D))
                    lap=lower(ap)
                    for jx in range(D):j[jx]+=weight*(lap[jx]-pap[jx])
        assert sum(j[i]*p[i] for i in range(D))==0
        return tuple(j)
V4=[((4,),Q(1)),((2,2),-Q(1,4))]
root=Path(__file__).resolve().parents[1]
def v6():
    r=json.loads((root/'results/ward6.json').read_text())
    return [(p,Q(r['rref'][i][-1])) for i,p in enumerate(((6,),(4,2),(2,2,2)))]
V8parts=[(8,),(6,2),(4,4),(4,2,2),(2,2,2,2)]
def fixture(seed):
    rng=random.Random(seed); ls=[(1,i+1) for i in range(6)]+[(1,0),(0,1)]
    ts=[(rng.randint(-5,5),rng.randint(-5,5)) for _ in range(6)]
    ts += [tuple(-sum(ls[i][a]*ts[i][b] for i in range(6)) for b in range(2)) for a in range(2)]
    ps=[outer(l,t) for l,t in zip(ls,ts)]
    assert add(*ps)==(0,)*D and all(dot(p,p)==0 and any(p) for p in ps)
    assert all(dot(p:=add(*(ps[i] for i in ids)),p) for ids in combinations(range(8),3))
    return ls,ts,ps

def waves(seed,kind):
    ls,ts,ps=fixture(seed); es=[outer((1,9),t) for t in ts]
    if kind=='mhv':es[:2]=[outer(l,(2,7)) for l in ls[:2]]
    if kind in ['scalar4','scalar4distinct']:
        axes=[4,4,5,5] if kind=='scalar4' else [4,5,6,7]
        es[:4]=[tuple(int(i==a) for i in range(D)) for a in axes]
    if kind=='scalar2minus':
        es[:2]=[tuple(int(i==a) for i in range(D)) for a in [4,5]]
        es[2]=outer(ls[2],(2,7))
    assert all(dot(p,e)==0 for p,e in zip(ps,es))
    return list(zip(ps,es))

def extract(ws):
    ids=tuple(range(8)); c=Poly(ws); contacts=[c.mon(p,ids) for p in V8parts]
    currents={}; masses={}; mix=Q(0); triple=Q(0)
    terms6=v6()
    for tri in combinations(ids,3):
        p=add(*(ws[i][0] for i in tri)); mass=dot(p,p); assert mass
        j=Poly([ws[i] for i in tri]).current(neg(p),V4)
        currents[tri]=tuple(Q(x,mass) for x in lower(j));masses[tri]=p
        other=tuple(i for i in ids if i not in tri)
        j6=Poly([ws[i] for i in other]).current(p,terms6)
        mix-=sum(x*y for x,y in zip(currents[tri],j6))
    graphs=0
    for a in currents:
        rest=tuple(i for i in ids if i not in a)
        for b in combinations(rest,3):
            if a>b:continue
            middle=tuple(i for i in rest if i not in b)
            w=[ws[i] for i in middle]+[(masses[a],currents[a]),(masses[b],currents[b])]
            triple+=Poly(w).vertex(V4);graphs+=1
    assert graphs==280
    Poly.power.cache_clear(); Poly.trace.cache_clear(); Poly.mon.cache_clear()
    return contacts,mix,triple

def main():
    import argparse
    ap=argparse.ArgumentParser();ap.add_argument('--seed',type=int,default=0);ap.add_argument('--kind',default='all');opts=ap.parse_args()
    seed=opts.seed
    while True:
        try:fixture(seed);break
        except AssertionError:seed+=1
    kinds=['plus','mhv','scalar4','scalar4distinct','scalar2minus'] if opts.kind=='all' else [opts.kind]
    data=[];rows=[];start=time.time()
    for kind in kinds:
        ws=waves(seed,kind); c,mix,tri=extract(ws); row=c+[-mix-tri]; rows.append(row)
        rec={'seed':seed,'kind':kind,'contact':list(map(str,c)),'mixed':str(mix),'triple_quartic':str(tri),'rhs':str(-mix-tri)};data.append(rec)
        print(json.dumps(rec),'elapsed',round(time.time()-start,2),flush=True)
        (root/f'results/ward8-{seed}-{opts.kind}.json').write_text(json.dumps({'data':data},indent=2)+'\n')
    piv,rr=ward6.solve(rows)
    out={'data':data,'pivots':piv,'rref':[[str(x) for x in r] for r in rr]}
    (root/f'results/ward8-{seed}-{opts.kind}.json').write_text(json.dumps(out,indent=2)+'\n')
    print('pivots',piv,'rref',out['rref'],flush=True)
if __name__=='__main__':main()

