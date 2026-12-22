"""The crossed 8-minors of a quadratic Veronese flag giving every surviving cubic four-plane horizontal label."""
from fifth_jet_contractions import *
from flint import fmpz_mat
from math import gcd
from itertools import combinations_with_replacement
from collections import defaultdict
def highest(shape,n):
    d=len(shape);B=list(combinations_with_replacement(range(d),2));edges=[];target=tuple(shape)
    for a in combinations(range(len(B)),8):
        deg=Counter(v for z in a for v in B[z]);diff=tuple(shape[j]-deg[j] for j in range(d))
        if min(diff)<0:continue
        if n==8:
            if max(diff)==0:edges.append((a,-1))
        else:
            st=tuple(j for j in range(d) for _ in range(diff[j]))
            if st in B:edges.append((a,B.index(st)))
    cons=defaultdict(Counter)
    def sorted0(a):
        if len(set(a))!=len(a):return None,0
        return tuple(sorted(a)),(-1)**sum(u>v for j,v in enumerate(a) for u in a[:j])
    for k,(a,b) in enumerate(edges):
        if n==9:
            w,sg=sorted0((*a,b))
            if sg:cons['alt',w][k]+=sg
        for g in range(d-1):
            for p,z in enumerate(a+((b,) if n==9 else ())):
                pair=B[z]
                if g+1 not in pair:continue
                c=pair.count(g+1);q=list(pair);q[q.index(g+1)]=g;h=B.index(tuple(sorted(q)))
                if p==8:cons[g,a,h][k]+=c
                else:
                    seq=list(a);seq[p]=h;t,sg=sorted0(seq)
                    if sg:cons[g,t,b][k]+=sg*c
    if not cons and len(edges)==1:return B,[(edges[0][0],edges[0][1],1)],1
    R=fmpz_mat([[c.get(i,0) for i in range(len(edges))] for c in cons.values()]);K,r=R.nullspace();assert r==1,(n,shape,len(edges),r)
    v=[int(K[i,0]) for i in range(len(edges))];den=gcd(*v);v=[x//den for x in v];return B,[(a,b,x) for (a,b),x in zip(edges,v) if x],len(edges)
def eval0(V,B,terms,n,W):
    T=np.stack([V[i]*V[j]%P for i,j in B]);den=0
    if n==8:
        for a,b,c in terms:den+=c*int(nmod_mat(T[list(a)].tolist(),P).det())
        return den*int(nmod_mat(W.tolist(),P).det())%P
    out=np.zeros(n,np.int64)
    for a,b,c in terms:
        M=T[list(a)]
        w=np.array([(-1)**i*int(nmod_mat(np.delete(M,i,axis=1).tolist(),P).det()) for i in range(n)],np.int64)
        out=(out+c*w*T[b])%P
    assert sum(map(int,out))%P==0
    return int(nmod_mat(np.vstack((W,out)).tolist(),P).det())
def solve(save):
    src=ROOT/'four-plane-pencil-labels.json';data=json.loads(src.read_bytes())['rows'];sites=json.loads((ROOT/'scalar-ogr-sampling.json').read_bytes())['rows'];out=[]
    for n,j,m,mu,nu,prev,l,u,unused in data:
        if j!=3 or not u:continue
        alpha=tuple(a-2 for a in mu if a>2);shape=(5,5,*alpha);B,terms,size=highest(shape,n)
        info=next(a for a in sites if a['n']==n);st,g=info['sites'][0][:2];pts=[row[2] for row in info['sites'][:4]];F,sg=fixtures(n,st,g,pts,2)
        vals=[]
        for t,frames in zip(pts,F):
            for z,V in enumerate(frames):
                Q=nmod_mat((V*sg).tolist(),P);N,d=Q.nullspace();N=np.array(N.tolist(),np.int64)[:,:d].T
                generic,N0=nmod_mat((V[:2]*sg).tolist(),P).nullspace();Z=np.array(generic.tolist(),np.int64)[:,:N0].T
                rng=random.Random(99636+t+n+z)
                extra=[v for v in N if np.any(v*v*sg) and int((v*v*sg).sum())%P]
                if n==9:assert extra
                a,b=V[:2];Y=np.array([[rng.randrange(1,P) for i in range(n-1)] for k in range(4)],np.int64);Y=np.hstack((Y,-Y.sum(axis=1)[:,None]))%P
                W=np.stack([0*a+1,a*a*sg%P,a*b*sg%P,b*b*sg%P,*Y])
                U=(np.vstack((V,extra[0])) if extra else V)[:len(shape)]
                first=eval0(U,B,terms,n,W);R=np.array([[rng.randrange(1,P) for k in range(N0)] for _ in alpha],np.int64)@Z%P
                ordinary=eval0(np.vstack((V[:2],R)),B,terms,n,W)
                vals.append([t,z,first,ordinary])
        assert any(x[3] for x in vals)
        print(n,mu,shape,size,len(terms),[(v[2],v[3]) for v in vals[:2]],flush=True)
        out.append(dict(n=n,mu=mu,shape=shape,templates=size,quadratics=B,terms=terms,evaluations=vals))
    z=dict(prime=P,input_sha256={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),src,ROOT/'flag_ogr_sampling.py',ROOT/'scalar-ogr-sampling.json')},rows=out)
    if save:(ROOT/'gale-cubic-labels.json').write_text(json.dumps(z,separators=(',',':'))+'\n',encoding='ascii')
if __name__=='__main__':solve('--save' in sys.argv)
