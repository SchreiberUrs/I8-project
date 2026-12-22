"""Resolve the physical GL4 highest multiplicities by scalar normal degree a."""
from A0006_physical_counts import *
from A0006_benchmark import controls

@cache
def pair_p(i,j,d,p):
    if p>d or p>16 or (d-p)%2:return {}
    b=(d-p)//2
    C=zero
    for r in range(max(0,p-8),min(8,p)+1):
        for s in range(max(0,i-r),min(b,b+p-r-j)+1):
            C+=S[r]*S[p-r]*V[s]*V[b-s]
    C*=ALT
    h={}
    for exp,c in C.terms():
        u,v,w=(int(k)-10-d for k in exp)
        if u>=v>=w>=0:
            assert c>0
            h[u,v,w]=int(c)
    return h

@cache
def blocks(i,j,d):
    return [(p,h) for p in range(d%2,min(d,16)+1,2) if (h:=pair_p(i,j,d,p))]
@cache
def conv(lam,g,wi,wj,d):
    return [(p,z) for p,B in blocks(wi,wj,d) if (z:=sum(q*B.get(k,0) for k,q in tensor_ghost(lam,g).items()))]
def main():
    target=(3,3,2,2);r=(3,2,1,0);signed=Counter()
    for perm in permutations(range(4)):
        signed[tuple(sorted((a+b-r[i] for a,b,i in zip(target,r,perm))))]+=sign(perm)
    result={}
    for g in range(3):
        final=Counter()
        for (i,j,k,l),coef in signed.items():
            if not coef:continue
            controls()
            for d in range(21+g):
                for p,A in blocks(i,j,d):
                    for lam,m in A.items():
                        for t,z in conv(lam,g,k,l,20+g-d):
                            a=(p+t+g)//2
                            assert 2*a==p+t+g
                            final[a]+=coef*m*z
        result[g]={a:n for a,n in sorted(final.items()) if n}
        assert sum(result[g].values())==[2864,16491,45772][g]
        assert all(n>0 for n in result[g].values())
    data=result[1]
    caps={a:(11+a)//2 for a in data}
    print(json.dumps(dict(multiplicities=result,ghost_one_max_forest_powers=caps),indent=2))
if __name__=='__main__': main()

