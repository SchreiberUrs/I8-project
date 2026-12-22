"""First horizontal five-plane normal symbol with the determinant and exterior-cokernel resolutions."""
from five_plane_labels import *
from five_plane_ideal_boundary import boundary
from collections import defaultdict
from itertools import combinations,combinations_with_replacement
from math import comb
@cache
def finit(d):
    weights=[tuple(-int(i==a)-int(i==b) for i in range(4)) for a,b in combinations(range(4),2)]
    out=Counter()
    for x in combinations_with_replacement(weights,d):out[tuple(sum(v[j] for v in x) for j in range(4))]+=1
    return out
@cache
def combine(z,d):
    ans=Counter();delta=(3,2,1,0)
    for w,m in finit(d).items():
        x=tuple(v+a+b for v,a,b in zip(z,delta,w))
        if len(set(x))<4:continue
        sg=(-1)**sum(x[i]<x[j] for i in range(4) for j in range(i+1,4))
        ans[tuple(v-a for v,a in zip(sorted(x,reverse=True),delta))]+=m*sg
    assert all(t>=0 for t in ans.values());return [(v,a) for v,a in ans.items() if a]
@cache
def bott(z,beta):
    n=4+len(beta);r=tuple(range(n,0,-1));x=tuple(t+i for t,i in zip(z+beta,r));u=sorted(map(abs,x),reverse=True)
    if not u[-1] or len(set(u))<n:return None
    leng=sum(t<0 for t in x)+sum((a<b)+(a+b<0) for i,a in enumerate(x) for b in x[i+1:])
    return leng,tuple(v-a for v,a in zip(u,r))
def enumerate_terms(n):
    r=n-6;out=[];t=r
    for beta in partitions(n-4,4):
        if sum(beta)%2:continue
        b=beta[0];k0=4+b
        while k0<13 and not boundary(beta,k0):k0+=1
        extra=k0-4-b;d=13-2*b-2*extra
        for i in range(t+1):
            for h in range(1+int(i>0)):
                for k in range(n):
                    u=d-h-k;positive=u>=0
                    if not positive and u>-6:continue
                    v=u if positive else -6-u
                    for a in range(v//2+1):
                        z=(v-a,)*2+(a,)*2
                        if not positive:z=tuple(-t-3 for t in reversed(z))
                        z=tuple(q+b-3+extra for q in z)
                        for zz,m in combine(z,i-h):
                            x=bott(zz,beta)
                            if x is None:continue
                            degree,hw=x;degree+=0 if positive else 5
                            level=degree-i-h-k
                            if level<=1:out.append((beta,i,h,k,m,level,hw))
    return out
def compute(n):
    rows=enumerate_terms(n);highest=set(v[-1] for v in rows);dom=[a for a in highest if not any(a!=b and all(v<=w for v,w in zip(a,b)) for b in highest)]
    subs=sorted(set().union(*(allsub(a) for a in dom)));idx={a:i for i,a in enumerate(subs)};C=[tuple(sorted(c,reverse=True)) for c in parts(n)];X=chars(n,subs,C)
    fac=factorial(n);t=n-6;cache0={};groups=defaultdict(Counter)
    for beta,i,h,k,m,level,hw in rows:
        key=(hw,i,k)
        if key not in cache0:
            v=sum(int(X[j,idx[hw]])*(fac//zc(c))*exterior_std(c)[k]*exterior_std(c)[t-i]*(-1)**(n-len(c)) for j,c in enumerate(C))
            assert v>=0 and v%fac==0
            cache0[key]=v//fac
        groups[beta][level]+=m*cache0[key]
    result=[]
    for beta,e in groups.items():
        inc=0
        for j in range(min(e),0):inc=e[j]-inc;assert inc>=0,(n,beta,j,inc)
        U=e[0]-inc;L=max(0,U-e[1]);assert U>=0,(n,beta,e)
        if U:result.append(dict(beta=beta,lower=L,upper=U,groups=sorted(e.items())))
    return dict(n=n,terms=len(rows),subshapes=len(subs),cells=result)
def run(save):
    rs=[]
    for n in (6,7,8,9):
        rec=compute(n);rs.append(rec);print(n,rec['terms'],len(rec['cells']),sum(c['lower'] for c in rec['cells']),sum(c['upper'] for c in rec['cells']),flush=True)
    data=dict(input_sha256={a.name:sha256(a.read_bytes()).hexdigest() for a in (Path(__file__),ROOT/'five_plane_labels.py',ROOT/'five_plane_ideal_boundary.py',ROOT/'FivePlaneCharacters.cs',ROOT/'FivePlaneCharacters.exe')},arities=rs)
    if save:(ROOT/'five-plane-rank-four-ideal.json').write_text(json.dumps(data,separators=(',',':'))+'\n',encoding='ascii')
if __name__=='__main__':run('--save' in sys.argv)
