"""Joint normal-extremal third-graviton dictionary on the rank-three simplex, by GL(5) shapes."""
from ward_simplex_representations import *
from itertools import combinations_with_replacement,permutations
from fractions import Fraction
from functools import lru_cache
import hashlib

def dimension(shape):
    return int(math.prod(Fraction(shape[i]-shape[j]+j-i,j-i) for i in range(5) for j in range(i+1,5)))

def frames(n,p,seed):
    rng=np.random.default_rng(seed)
    base=np.zeros((5,6),dtype=np.int64)
    for j in range(5):
        base[j,:j+1]=1;base[j,j+1]=-(j+1)
    ans=[]
    for i in range(n):
        v=base.copy()
        for _ in range(8):
            while True:
                q=rng.integers(0,p,6);q[-1]=-sum(q[:-1])%p;h=int(q@q)%p
                if h:break
            v=(v-2*((v@q)*pow(h,-1,p)%p)[:,None]*q)%p
        assert np.array_equal(v@v.T%p,base@base.T%p) and not np.any(v.sum(axis=1)%p)
        ans.append(v)
    return np.stack(ans)

@lru_cache(None)
def signs(n):
    return [(s,(-1)**sum(s[i]>s[j] for i in range(n) for j in range(i+1,n))) for s in permutations(range(n))]
def minor(dot,rows,p):
    n=len(rows)
    if not n:return 1
    if n==1:return dot(rows[0],rows[0])
    result=0
    for s,sg in signs(n):
        v=dot(rows[0],rows[s[0]])
        for i in range(1,n):v=v*dot(rows[i],rows[s[i]])%p
        result=result+sg*v
    return result%p

def tests(shape,p,more=6):
    d=dimension(shape);n=min(d,(d+5)//6+more)
    L=frames(n,p,4471);R=frames(n,p,5871)
    heights=[sum(x>j for x in shape) for j in range(8)]
    root=next(x for x in range(2,p) if pow(x,3,p)==p-1 and pow(x,2,p)!=1)
    # Each raw minor of order five is det of the compressed sign times the fixed frame norms.
    fullnorm=int(math.prod(j*(j+1) for j in range(1,6)))%p
    keep=sorted(set(heights))
    matrices=np.zeros((2,6,n,n),np.int64)
    for shift in range(6):
        right=np.roll(R,shift,axis=2)
        for mask in range(32):
            signed=right.copy()
            for j in range(5):
                if mask>>j&1:signed[:,:,j]*=-1
            cache={}
            def dot(a,b):
                k=a,b
                if k not in cache:cache[k]=L[:,a]@signed[:,b].T%p
                return cache[k]
            # det(P_W D|W)=det(D) <e,D e>.
            det=fullnorm*(-1)**(shift+mask.bit_count())*(6-2*mask.bit_count())*pow(6,-1,p)%p
            for side in (0,1):
                z=1
                for h in keep:
                    r=h if side==0 else 5-h
                    rows=tuple(range(h)) if side==0 else tuple(range(h,5))
                    v=det if r==5 else minor(dot,rows,p)
                    for _ in range(heights.count(h)):z=z*v%p
                matrices[side,shift]+=z
    blocks=[]
    for a in range(6):
        coeff=[pow(root,(-a*s)%6,p) for s in range(6)]
        t=[sum(x*q for x,q in zip(t0,coeff))%p for t0 in matrices]
        # A stacked rectangular test gives an exact lower bound for the joint map.
        rank=lambda m:int(nmod_mat(m.tolist(),p).rank())
        blocks.append([rank(t[0]),rank(t[1]),rank(np.vstack(t))])
    ranks=[sum(b[j] for b in blocks) for j in range(3)]
    assert max(ranks)<=d,(shape,blocks,ranks,d)
    return dict(shape=shape,dimension=d,samples=n,blocks=blocks,total_ranks=ranks)

def main(degree,p,save):
    f=ROOT/f'ward-three-gravitons-degree-{degree}-{p}.json'
    prior=json.loads(f.read_bytes())['results'] if f.exists() else {}
    st=monotonic()
    for sh in combinations_with_replacement(range(9),5):
        if sum(sh)!=degree:continue
        shape=tuple(reversed(sh));key=','.join(map(str,shape))
        if key in prior or ('--cap' in sys.argv and dimension(shape)>int(sys.argv[sys.argv.index('--cap')+1])):continue
        val=tests(shape,p);prior[key]=val
        if save:f.write_text(json.dumps(dict(prime=p,complement_degree=degree,source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),results=prior),indent=2)+'\n',encoding='ascii')
        print(shape,val['total_ranks'],val['dimension'],'seconds',round(monotonic()-st,1),flush=True)
if __name__=='__main__': main(int(sys.argv[1]),int(sys.argv[2]),'--save' in sys.argv)

