"""Exact derived numerator for the successive longitudinal hardening quotients at five soft labels."""
from B7_five_branch import *
from B7_five_raw_sizes import irrdim
def shape_dim(w,n):
    t=w+n;r=(9,7,5,3,1);z=0
    for sc in ([(3,1,1,1)] if t%2 else [(4,0,0,0),(2,2,2,0)]):
        if t<sc[0]:continue
        v=tuple(x+y for x,y in zip((t,*sc),r))
        for i in range(5):
            for sg in (-1,1):
                d=(v[0]-sg*v[i])//2
                if d<=w:z+=sg*(-1)**i*comb(w-d+8,8)*irrdim(tuple(x-y for x,y in zip(v[:i]+v[i+1:],r[1:])))
    return z
@cache
def hdef(w,n):
    U=defect(w+2,n);D=defect(w,n)
    z={a:U.get(a,0)-D.get(a,0) for a in set(U)|set(D)}
    assert min(z.values(),default=0)>=0
    return {q:c for q,c in z.items() if c}
def main(w):
    # Multiplication by the opposite longitudinal component maps to z.z.
    # Reflexivity ensures exact inclusion of the fibrewise harmonic quotient.
    delta=[shape_dim(w+2,n)-shape_dim(w,n) for n in range(w+7)];n0=next(i for i,v in enumerate(delta) if v)
    orb=[];rows=[];sounds=set()
    for k in range(5):
        for n,K in [(n0,True),*((n,False) for n in range(n0,w+6))]:
            many=addspin(sym(k),(n+w)%2) if K else sym(k)
            q=4-k+(not K);A=8+n;ks=k+int(K)
            for mu,v in many.items():
                bi=bbd(mu,A-18,ks)
                if bi is None:continue
                i,l=bi;h=q+i+A-18
                if not 0<=h<=4:continue
                # Degree-one/two/three are sufficient for the physical group.
                if h not in (1,2,3):continue
                orb.append((h,k,n,K,i,l,v))
                u=bchar((2*(w+2),0,0,0)) if K else hdef(w,n)
                C=mul(exgrav(4-k),u)
                m=v*sum(c*mult(C,lam) for lam,c in branch(l).items())
                if m:rows.append(dict(h=h,k=k,n=n,K=K,i=i,D8=l,m=m))
    dims=[sum(r['m'] for r in rows if r['h']==h) for h in (1,2,3)]
    p=R/f'B7-five-hardening-{w}-{w+2}.json';p.write_text(json.dumps(dict(old=w,new=w+2,first_n=n0,first_physical_dimensions=delta,rows=rows,dims=dims,inputs={q.name:sha256(q.read_bytes()).hexdigest() for q in (Path(__file__),R/'B7_five_branch.py')}),separators=(',',':'))+'\n')
    print(w,'to',w+2,'min',n0,'dims',dims,'hits',[(r['h'],r['n'],r['i'],r['m']) for r in rows],sha256(p.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':
    import sys
    for w in map(int,sys.argv[1:]):main(w)

