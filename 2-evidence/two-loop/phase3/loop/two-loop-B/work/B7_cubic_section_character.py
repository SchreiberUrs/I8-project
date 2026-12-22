"""Exact whole-column cubic regularity on alternating conserved hard Schur sections."""
from B7_hard_longitudes import *
from itertools import permutations
from functools import cache
@cache
def pieri(lam,d):
    if d<0:return ()
    if d==0:return (lam,)
    ls=lam+(0,)
    ans=[]
    for ds in product(*(range(min(d,ls[j]-ls[j+1])+1) for j in range(len(lam)))):
        if sum(ds)==d:ans.append(tuple(a-b for a,b in zip(lam,ds) if a>b))
    return tuple(ans)
@cache
def hard_mult(n,q):
    return mult(n,q) if len(q)<n else 0
@cache
def remove(n,q,ds):
    if not ds:return hard_mult(n,q)
    return sum(remove(n,v,ds[1:]) for v in pieri(q,ds[0]))
@cache
def sym2parts(b):
    return [tuple(2*z for z in v if z) for v in parts(b,b)] if b else [()]
@cache
def jt(s):
    l=len(s);r=Counter()
    for p in permutations(range(l)):
        deg=tuple(s[i]-i+p[i] for i in range(l))
        if min(deg,default=0)<0:continue
        sg=(-1)**sum(x>y for i,x in enumerate(p) for y in p[i+1:])
        r[tuple(sorted([v for v in deg if v],reverse=True))]+=sg
    return r
@cache
def cubic(n,q):
    D=sum(q);assert D>=3*n-1 and D>=2*(n-2)
    co=[]
    for k in range(n-1):
        t=0
        for a in range(k+1):
            for b in range(k+1-a):
                for v in sym2parts(b):
                    for d,sg in jt(v).items():
                        ds=tuple(sorted(d+((a,) if a else ()),reverse=True))
                        t+=sg*remove(n-k,q,ds)
        assert t>=0;co.append(t)
    val=sum((-1)**i*a for i,a in enumerate(co));assert 0<=val<=co[0],(n,q,co)
    return val,co
def main():
    ctrl=[(6,(9,9,2,1),7),(5,(8,8,3),5),(5,(8,8,2,1),3),(5,(9,9),0),(6,(8,8,2,2,2),0)]
    for n,q,target in ctrl:
        v,row=cubic(n,q);print('control',n,q,v,row,flush=True);assert v==target
    src=R/'B7-hard-longitudes.json';base=json.loads(src.read_bytes());data=[]
    for n,q,m in base['shapes']:
        v,co=cubic(n,tuple(q));assert co[0]==m
        data.append(dict(n=n,shape=q,regular=v,sign=m,cech=co))
    table={(a['n'],tuple(a['shape'])):a['regular'] for a in data}
    doc,U,g,e=build();rows,its,labels,shapes=iterate(doc,U,g,e,table)
    print('shapes',Counter((a['n'],bool(a['regular'])) for a in data),'cases',sum(bool(r['regular']) for r in rows),Counter(len(r['remaining']) for r in rows if r['regular']),flush=True)
    p=R/'B7-cubic-section-character.json';p.write_text(json.dumps(dict(shapes=data,controls=ctrl,rows=rows,iterations=its,inputs={t.name:sha256(t.read_bytes()).hexdigest() for t in (Path(__file__),R/'B7_hard_longitudes.py',src,R/'B7-anchor-soft-lattice.json')}),separators=(',',':'))+'\n')
    print(sha256(p.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':main()
