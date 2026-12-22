"""Separate coefficient extraction on D7 and the Spin16 to Spin9 restriction."""
from B7_five_soft_zero_grade import *
from functools import cache
from itertools import combinations_with_replacement,permutations
spin=[q for q in product((-1,1),repeat=7) if prod(q)==1]
def dom(x):
    q=sorted(map(abs,x),reverse=True);q[-1]*=(-1)**sum(v<0 for v in x);return tuple(q)
@cache
def weight(n,w):
    if not n:return int(not any(w))
    if any(abs(x)>n or (x-n)%2 for x in w):return 0
    z=sum(weight(n-a,dom(tuple(x-a*u for x,u in zip(w,q)))) for a in range(1,n+1) for q in spin)
    assert z%n==0
    return z//n
def mult(n,lam):
    r=rho(7);v=tuple(x+y for x,y in zip(lam,r))
    def go(i,past,delta,sg):
        if i==7:return sg*weight(n,dom(delta))
        z=0
        for j in range(7):
            if j in past:continue
            perm=(-1)**sum(k>j for k in past)
            for x in (set((r[j],-r[j]))):
                h=v[i]-x
                if abs(h)<=n:z+=go(i+1,(*past,j),(*delta,h),sg*perm)
        return z
    return go(0,(),(),1)
def restrict():
    pos=[(1,*v) for v in product((-1,1),repeat=3)];out=[]
    rr=(7,5,3,1)
    for parity in (0,1):
        wc=Counter()
        for s in product((-1,1),repeat=8):
            if sum(i<0 for i in s)%2!=parity:continue
            w=[sum(a*b for a,b in zip(s,c)) for c in zip(*pos)];assert all(z%2==0 for z in w)
            wc[tuple(x//2 for x in w)]+=1
        labels={}
        for lam in wc:
            if tuple(sorted(lam,reverse=True))!=lam or lam[-1]<0:continue
            v=0
            for p in permutations(range(4)):
                ss=(-1)**sum(a>b for j,a in enumerate(p) for b in p[j+1:])
                for sg in product((-1,1),repeat=4):
                    w=tuple(x+y-k*rr[t] for x,y,k,t in zip(lam,rr,sg,p));v+=ss*prod(sg)*wc[w]
            assert v>=0
            if v:labels[lam]=v
        assert (0,0,0,0) not in labels;out.append(labels)
    return out
def main():
    V=syms(5)
    for n in range(6):
        D={}
        for v in combinations_with_replacement(range(n%2,n+1,2),7):
            q=tuple(reversed(v))
            for h in set((q[-1],-q[-1])):
                lam=(*q[:-1],h);m=mult(n,lam);assert m>=0
                if m:D[lam]=m
        assert D==V[n]
    x=restrict();print('independent spin powers and restrictions',x,flush=True)
    p=R/'B7-five-zero-check.json';p.write_text(json.dumps(dict(restriction=[[list(k)+[v] for k,v in q.items()] for q in x],weyl_dimensions=[sum(dim(q)*c for q,c in d.items()) for d in V],inputs={q.name:sha256(q.read_bytes()).hexdigest() for q in (Path(__file__),R/'B7-five-soft-zero-grade.json')}),separators=(',',':'))+'\n')
    print(sha256(p.read_bytes()).hexdigest())
if __name__=='__main__':main()
