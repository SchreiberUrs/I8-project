"""Finite transverse generator census for five soft labels, before transferred maps."""
from B7_five_soft_supported import *
from math import comb,prod
from fractions import Fraction as F
@cache
def hmul(lam,n):
    # Doubled highest weights. Pieri for a horizontal strip of size n.
    if n<0:return ()
    l=lam
    return tuple((l[0]+2*(n-a-b-c),l[1]+2*a,l[2]+2*b,l[3]+2*c)
        for a in range(min(n,(l[0]-l[1])//2)+1)
        for b in range(min(n-a,(l[1]-l[2])//2)+1)
        for c in range(min(n-a-b,(l[2]-l[3])//2)+1))
@cache
def op(lam,u,kind,v):
    z=Counter()
    if not v:z.update(hmul(lam,u))
    elif kind=='B':
        for t in hmul(lam,u):z.update(hmul(t,1))
        z.subtract(hmul(lam,u+1))
    else:
        for t in hmul(lam,u):
            for a in range(4):
                if a==3 or t[a]>t[a+1]:
                    q=list(t);q[a]-=2;z[tuple(q)]+=1
        z.subtract(hmul(lam,u-1))
    assert min(z.values(),default=0)>=0
    det=2 if kind=='B' else 1
    return tuple((tuple(x-det for x in q),c) for q,c in z.items() if c)
def singles(E):
    for v in (0,1):
        u=E+1-v
        if u>=1:yield u,'B',v
        u=E-1+v
        if u>=0:yield u,'F',v
def dim(q):
    x=prod(F(q[i]-q[j]+2*(j-i),2*(j-i)) for i,j in combinations(range(4),2))
    assert x.denominator==1
    return x.numerator
@cache
def dim1(E):
    return sum(dim(w)*c for u,k,v in singles(E) for w,c in op(U,u,k,v))
@cache
def active(n,E):
    if n==0:return {U:1} if E==0 else {}
    z=Counter()
    for e in range(E+1):
        for lam,c in active(n-1,E-e).items():
            for u,k,v in singles(e):
                for q,b in op(lam,u,k,v):z[q]+=c*b
    assert all(sum(q)==2*(E-3*n) for q in z)
    return z
@cache
def rawdim(n,E):
    return int(E==0) if n==0 else sum(dim1(e)*rawdim(n-1,E-e) for e in range(E+1))
@cache
def verts(x,y,xe,ye,j):
    z={U:1}
    for k,n in ((3,x-xe),(2,xe),(4,y-ye),(3,ye),(1,j)):z=mul(z,syms(k,n))
    return {tuple(2*i for i in q):v for q,v in z.items()}
rho=(6,4,2,0)
@cache
def alt(lam):
    v=add(lam,rho)
    return [(tuple(v[k] for k in p),sgn) for p,sgn in PER]
def num(C,Z,req):
    target=add(req,rho)
    total=0
    for lam,c in C.items():
        if (req[0]-lam[0])%2:continue
        z=sum(sg*Z.get(tuple(a-b for a,b in zip(target,q)),0) for q,sg in alt(lam))
        assert z>=0
        total+=z*c
    return total
def main():
    src=R/'B7-five-soft-supported.json';old=json.loads(src.read_bytes());out={};tested=set()
    for h in (1,2,3):
        rr=[]
        for row in old['windows'][str(h)]:
            x,y,j=row['x'],row['y'],row['pole_extra'];n=5-x-y;g=row['g'];i=row['i']
            wt=row['ce_weight'];req=tuple(2*w-g-6-2*j for w in wt)
            for xe,ye in product(range(x+1),range(y+1)):
                E=18+g-x-y-xe-ye
                if E<0:continue
                C=active(n,E)
                if not C:continue
                tested.add((n,E))
                z=num(C,verts(x,y,xe,ye,j),req)
                if z:rr.append(dict(i=i,ce=wt,g=g,j=j,x=x,y=y,ell_X=xe,ell_Y=ye,active=n,active_e=E,multiplicity=z))
        vv=[q for q in rr if q['active']==0]
        assert sum(r['multiplicity'] for r in vv)==sum(r['multiplicity'] for r in old['all_vertex'][str(h)])
        out[h]=rr
        print(h,'rows',len(rr),'by-active',[(n,sum(v['multiplicity'] for v in rr if v['active']==n)) for n in range(6)],'orders',sorted(Counter(v['j'] for v in rr).items()),flush=True)
    for n,e in tested:
        assert sum(dim(q)*c for q,c in active(n,e).items())==rawdim(n,e)
    p=R/'B7-five-soft-flavours.json';p.write_text(json.dumps(dict(rows=out,dimension_checks=sorted(tested),inputs={q.name:sha256(q.read_bytes()).hexdigest() for q in (Path(__file__),src,R/'B5-pure-translation-ledger.md')}),separators=(',',':'))+'\n')
    print(sha256(p.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':main()
