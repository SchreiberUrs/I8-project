"""Pull a genuine five-dimensional pair cut through every stationary
six-wave exterior sector. The common hard contraction removes three rows
before a batched exterior power on the remaining six columns."""
from A0010_modstate import *
from A0010_3210_transpose import row as transposed,unpack
from collections import Counter

@cache
def low():
    r=transposed()[0];z=[Counter() for _ in range(5)]
    for k,v in r.items():
        q=unpack(k);assert all((x&3)==1 for x in q)
        q=tuple(sorted(x^3 for x in q));b=q[0].bit_count()-2
        assert all(x.bit_count()==2+b for x in q)
        z[b][q]+=v
    return z
@cache
def rows(name,b):
    if name=='low':
        data=list(low()[b].items());j=3
    else:
        j=int(name[-1])+3
        inp=json.loads((Path(__file__).parent/'A0010-3210-sectors.json').read_bytes())
        data=[(unpack(k),v) for k,v in inp['contractions'][name][str(b)]]
    if not data:return [],[],None
    words=sorted({x for q,v in data for x in q});ix={x:i for i,x in enumerate(words)}
    seq=[]
    for q,v in data:
        q=sorted(q,key=lambda x:((x>>(2*(j-3)))&3)!=2)
        seq.append((tuple(ix[a] for a in q),v))
    l=sorted({q[:2] for q,v in seq});r=sorted({q[2:] for q,v in seq})
    li={q:i for i,q in enumerate(l)};ri={q:i for i,q in enumerate(r)}
    K=np.zeros((len(l),len(r)),dtype=np.int64)
    for q,v in seq:K[li[q[:2]],ri[q[2:]]]+=v
    return words,[np.array(l).T,np.array(r).T],K%P

def minors_by_degree(j,i,row,s,words,b):
    hc=np.array([row(k,int(k==2)) for k in range(3)],dtype=object)
    red,p=F.reduce(hc,5)
    if len(p)!=3:raise ValueError('hard contraction deficient')
    fac=F.det3(hc[:,p])*(-1)**sum(v-k for k,v in enumerate(p))
    keep=[k for k in range(9) if k not in p]
    table={};vs=[];tuples=[];weights=[]
    for word in words:
        active=[]
        for k in range(3,7):
            m=(word>>(2*(k-3)))&3
            for a in (0,1):
                if not (m>>a)&1:continue
                key=(k,a,k in (j,i) and m==3)
                if key not in table:
                    rr=row(*key);table[key]=len(vs);vs.append((rr-rr[p]@red)[keep])
                active.append(table[key])
        assert len(active)==2+b;tuples.append(active)
        w=(word>>(2*(i-3)))&3 if i>=3 else -1
        weights.append(fac*s if w in (0,3) else fac)
    v=F.pack(np.array(vs,dtype=object));ids=np.array(tuples,dtype=int)
    finals=[(0,1,*[2+x for x in ix]) for ix in combinations(range(4),b)]
    def needed(n):return sorted({x for S in finals for x in combinations(S,n)})
    prev={():F.unit[:,None]}
    for n in range(1,3+b):
        curr={};w=v[:,ids[:,n-1]]
        for S in needed(n):
            val=0
            for h,index in enumerate(S):
                term=F.mul(prev[S[:h]+S[h+1:]],w[:,:,index])
                val=val+term if (n-1-h)%2==0 else val-term
            curr[S]=val%P
        prev=curr
    X=np.stack([prev[S] for S in finals],axis=-1)
    if b==3:
        X=X[:,:,::-1]*np.array([1,-1,1,-1])
        X=X@V.J.K.JR%P
    return F.mul(X,F.pack(np.array(weights,dtype=object))[:,:,None])

def pull_degree(X,pp,K):
    n=X.shape[-1];pa,pb=np.array(list(combinations_with_replacement(range(n),2))).T
    dim=len(pa);z=[]
    for u,v in pp:
        x,y=X[:,u],X[:,v]
        z.append((F.mul(x[:,:,pa],y[:,:,pb])+F.mul(x[:,:,pb],y[:,:,pa]))%P*pow(2,-1,P)%P)
    ll,rr=z;right=const_gemm(K,rr.transpose(1,0,2).reshape(K.shape[1],-1)).reshape(len(ll[0]),F.N,dim).transpose(1,0,2)
    return F.mm(ll.transpose(0,2,1),right).reshape(F.N,-1)

def pull_sectors(name,j,i,rf,s):
    out=[np.zeros((F.N,n),dtype=np.int64) for n in (1,100,441)]
    for b in range(5):
        words,pp,K=rows(name,b)
        if not words:continue
        X=minors_by_degree(j,i,rf,s,words,b);q=min(b,4-b)
        out[q]=(out[q]+pull_degree(X,pp,K))%P
    return out

