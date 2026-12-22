"""Off-forward scalar tree pairs: exact finite-field recoil and factorized forbidden-channel forest."""
from fractions import Fraction as F
from itertools import combinations
from functools import cache
from pathlib import Path
import hashlib,json,sys,random
from three_cut_susy import mat,add,sq,det,neg,solve
# Series of momentum matrices only need degree two in the chosen affine physical recoil.
def spin_sum(legs):return tuple(map(sum,zip(*(mat(p) for p in legs))))
def proper_subsets(mask):
    i=(mask-1)&mask
    while i:
        yield i;i=(i-1)&mask

def sub(a,b):return tuple(i-j for i,j in zip(a,b))
def sample(n,a,t):
    rng=random.Random(3231+n)
    lam=[(1,k) for k in rng.sample(range(2,70),n+3)]
    legs=[(v,tuple(rng.sample(range(-20,20),2))) for v in lam[:n-2]]
    legs+=solve(tuple(-i for i in spin_sum(legs)),*lam[n-2:n])
    if a==0:
        c=[((1,2),(2,3)),((2,-1),(2,3)),((-3,-1),(2,3))]
    else:
        target=tuple(-i for i in mat(legs[0]))
        c=[(lam[n],(7,9))]
        c+=solve(sub(target,mat(c[0])),*lam[n+1:n+3])
    src=legs[:a]+c
    cut_opp=[]
    # Independent null shifts lift all three cherries and the total external soft line.
    for j,p in enumerate(c):
        v,w=neg(p)
        v=(v[0]+t*(j+1),v[1]+t*(2-j))
        w=(w[0]+t*(j+3),w[1]-t*(1+j*j))
        cut_opp.append((v,w))
    big=legs[a:n-2]+cut_opp
    end=solve(tuple(-i for i in spin_sum(big)),*lam[n-2:n])
    dest=legs[a:n-2]+end+cut_opp
    assert not any(spin_sum(src)) and not any(spin_sum(dest))
    return src,dest

def masks(m):
    ext=(1<<(m-3))-1
    cc=[1<<k for k in range(m-3,m)]
    return ext,[cc[i]|cc[j] for i,j in combinations(range(3),2)]

def flagged(n,m):
    ext,cc=masks(m)
    k=m-3
    return ([ext] if k in (n,n-1) else [])+(
            [ext^(1<<i) for i in range(k)] if k==n else [])

def children(tree):
    if isinstance(tree,int):return tree
    return children(tree[0])|children(tree[1])
@cache
def rooted(items):
    if len(items)==1:return (items[0],)
    allmask=(1<<len(items))-1;out=[]
    for m in proper_subsets(allmask):
        if not m&1:continue
        lhs=tuple(v for i,v in enumerate(items) if m>>i&1)
        rhs=tuple(v for i,v in enumerate(items) if not(m>>i&1))
        out.extend((a,b) for a in rooted(lhs) for b in rooted(rhs))
    return tuple(out)
def tree_edges(tree,whole=True):
    if isinstance(tree,int):return ()
    return (() if whole else (children(tree),))+tree_edges(tree[0],False)+tree_edges(tree[1],False)

def verify(n,a,p):
    k=n-a;src,dest=sample(n,a,F(0));m=k+3;U=(1<<m)-1;mark=1<<(m-1)
    def canon(s):return U^s if s&mark else s
    bad=list(map(canon,flagged(n,m)))
    cherries=list(map(canon,masks(m)[1]))
    # For empty side all three cherry diagrams are bubble diagrams. For singleton verify
    # any one prescribed cherry on the other side; the three left channels are disjoint.
    veto=tuple(sorted(set(bad+(cherries if a==0 else cherries[:1]))))
    def md(x):return x.numerator*pow(x.denominator,-1,p)%p
    tables=[]
    for t in map(F,range(5)):
        mom=sample(n,a,t)[1]
        ps=[mat(v) for v in mom]
        tab=[]
        for mask in range(U+1):
            vec=[sum((v[j] for i,v in enumerate(ps) if mask>>i&1),F()) for j in range(4)]
            tab.append(md(sq(vec)))
        tables.append(tab)
    @cache
    def mass(mask):
        # Newton forward difference interpolation, explicit degree at most four.
        vals=[row[mask] for row in tables];out=[0]*5;poly=[1]
        for i in range(5):
            for j,z in enumerate(poly):out[j]=(out[j]+vals[0]*z)%p
            vals=[(b-a)%p for a,b in zip(vals,vals[1:])]
            if i<4:
                q=[0]*(len(poly)+1)
                for j,z in enumerate(poly):
                    q[j]-=i*z
                    q[j+1]+=z
                poly=[v*pow(i+1,-1,p)%p for v in q]
        return out
    # Use Taylor coefficients up to four above the valuation. For a product of propagators
    # that suffices for its constant and every negative power since the actual order is <=4.
    def times(x,y):
        a,A=x;b,B=y
        return a+b,tuple(sum(A[i]*B[j-i] for i in range(j+1))%p for j in range(5))
    unit=(0,(1,0,0,0,0))
    @cache
    def prop(mask):
        z=mass(mask);v=next(i for i,t in enumerate(z) if t)
        z=z[v:]+[0]*5;ans=[pow(z[0],-1,p)]
        for j in range(1,5):ans.append(-ans[0]*sum(z[i]*ans[j-i] for i in range(1,j+1))%p)
        return -v,tuple(ans)
    def product_edges(edges):
        v=unit
        for e in edges:v=times(v,prop(e))
        return v
    def store(out,v,w=1):
        deg,arr=v
        assert deg>=-4,deg
        for j,val in enumerate(arr):
            if deg+j<=0:out[deg+j+4]=(out[deg+j+4]+w*val)%p
    cases=[tree_edges(t) for t in rooted(tuple(1<<i for i in range(m-1)))]
    expected=0;forbidden=0;combined=[0]*5;maxpole=0

    for edges in cases:
        if set(edges)&set(veto):
            forbidden+=1
        else:
            # For the singleton a different non-forbidden cherry is regular.
            assert all(tables[0][e] for e in edges)
            expected=(expected+product_edges(edges)[1][0])%p
        degree,arr=product_edges(edges);maxpole=max(maxpole,-degree)
    # The forest term is built from separate lower trees joined by fixed propagators.
    termcount=0
    for size in range(len(veto)+1):
        for subset in combinations(veto,size):
            if any(A&B and A&B not in (A,B) for A,B in combinations(subset,2)):continue
            vertices=[]
            for V in (*subset,U):
                small=[q for q in subset if q!=V and q&V==q]
                direct=[q for q in small if not any(q!=b and q&b==q for b in small)]
                used=sum(direct);loose=[1<<i for i in range(m) if V>>i&1 and not used>>i&1]
                blocks=direct+loose+([U^V] if V!=U else [])
                vertices.append([tree_edges(t) for t in rooted(tuple(blocks[:-1]))])
            from itertools import product
            for pieces in product(*vertices):
                store(combined,product_edges(subset+sum(pieces,())),(-1)**size)
            termcount+=1
    assert combined==[0,0,0,0,expected],(n,a,p,combined,expected)
    return dict(n=n,left=a,prime=p,big_binary_trees=len(cases),removed=forbidden,
                compatible_forests=termcount,max_pole=maxpole,finite=expected)
def main():
    out=[verify(n,a,p) for n in (4,5) for a in (0,1) for p in (65521,65537)]
    here=Path(__file__).resolve().parent
    rc=dict(checks=out,inputs={x.name:hashlib.sha256(x.read_bytes()).hexdigest() for x in (Path(__file__),here/'three_cut_susy.py')})
    print(json.dumps(rc,indent=2))
    if '--save' in sys.argv:(here/'exceptional-tree-forest.json').write_text(json.dumps(rc,indent=2)+'\n',encoding='ascii')
if __name__=='__main__':main()
