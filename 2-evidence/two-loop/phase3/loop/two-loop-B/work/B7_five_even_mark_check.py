"""Independent tensor-spinor branching and direct Spin11 weight extraction for the first raised slice."""
from B7_five_branch import *
from math import gcd
def add(A,B,s=1):
    z=Counter(A)
    for q,n in B.items():z[q]+=s*n
    return {q:n for q,n in z.items() if n}
def power(A,n,sym=False):
    V=[{b0:1}]
    for i in range(1,n+1):
        z=Counter()
        for j in range(1,i+1):
            C=mul(V[i-j],{tuple(x*j for x in q):v for q,v in A.items()})
            sg=1 if sym else (-1)**(j-1)
            for q,v in C.items():z[q]+=sg*v
        assert all(v>=0 and v%i==0 for v in z.values())
        V.append({q:v//i for q,v in z.items() if v})
    return V[-1]
vec={q:1 for q in [b0,*[tuple(2*s*int(i==k) for i in range(4)) for k in range(4) for s in (-1,1)]]}
sp={q:1 for q in product((-1,1),repeat=4)}
fund={b0:1};grav=add(power(vec,2,True),fund,-1);flux=power(vec,3);bos=add(grav,flux);fer=add(mul(sp,vec),sp,-1)
@cache
def dchar(q):
    if len(set(q))==1 and not q[0]:return fund
    if max(q)==2:
        j=sum(a!=0 for a in q)
        if j<8:return power(sp,j)
        plus=add(add(power(bos if q[-1]>0 else fer,2,True),fund,-1),power(sp,4),-1)
        return plus
    assert all(abs(a) in (1,3) for a in q)
    r=sum(abs(a)==3 for a in q);d,e=(bos,fer) if q[-1]>0 else (fer,bos)
    return add(mul(power(sp,r),d),mul(power(sp,r-1),e),-1) if r else d
@cache
def independently(w,n):
    b=power(vec,w,True);whole=mul(b,fer if (n+w)%2 else bos);scs=[(3,1,1,1)] if (n+w)%2 else [(4,0,0,0),(2,2,2,0)]
    phys=[chardom('B',(n+w,*q)) for q in scs if n+w>=q[0]]
    z={q:m-sum(ch.get(dom((n-w,*q)),0) for ch in phys) for q,m in whole.items()}
    assert min(z.values(),default=0)>=0
    return {q:m for q,m in z.items() if m}
@cache
def mults(q):
    C=dchar(q);parts={u:mult(C,u) for u in C if u==dom(u)};return {u:n for u,n in parts.items() if n}
def main(w=2):
    p=R/f'B7-five-one-mark-{w}.json';d=json.loads(p.read_bytes());rc={}
    for r in d['rows']:rc[r['h'],r['k'],r['n'],r['K'],tuple(r['D8'])]=r['multiplicity']
    allv=Counter()
    for r in d['all_orbital']:
        h,k,n,K,q=r['h'],r['k'],r['n'],r['K'],tuple(r['D8'])
        assert mults(q)==branch(q)
        u=power(vec,w,True) if K else independently(w,n)
        if not K:assert u==defect(w,n)
        C=mul(power(grav,4-k),u)
        z=r['c']*sum(m*mult(C,a) for a,m in mults(q).items())
        assert z==rc.get((h,k,n,K,q),0);allv[h]+=z
    if w==2:assert allv=={1:10,2:32,3:18}
    r=R/f'B7-five-one-mark-{w}-check.json';r.write_text(json.dumps(dict(adjacent=allv,exact_lower=max(0,allv[2]-allv[1]-allv[3]),inputs={q.name:sha256(q.read_bytes()).hexdigest() for q in (p,Path(__file__),R/'B7_five_branch.py')}),separators=(',',':'))+'\n')
    print('gamma-trace and direct restriction checks',allv,sha256(r.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':
    import sys
    main(int(sys.argv[1]) if len(sys.argv)>1 else 2)

