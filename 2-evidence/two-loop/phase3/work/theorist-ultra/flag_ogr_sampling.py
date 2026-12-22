"""Crossed orthogonal flag sections from contracted squared flag minors at fixed ordinary three-plane centers."""
from scalar_ogr_sampling import *
import os
if os.getenv('I8_FLINT_PATH'):sys.path.insert(0,os.environ['I8_FLINT_PATH'])
from flint import nmod_mat
from time import monotonic
import random
def fixtures(n,start,group,sites,nframe):
    aa,s,ops=data(n,start);sign=tuple(map(int,s));plus=[i for i,x in enumerate(sign) if x==1];minus=[i for i,x in enumerate(sign) if x==-1]
    def rot(M,i,j,t,eps):
        u,v=t.numerator,t.denominator;tt=u*pow(v,-1,P)%P;z=eps[i]*eps[j];d=pow((1+z*tt*tt)%P,-1,P);c=(1-z*tt*tt)*d%P;b=2*tt*d%P
        x=M[:,i].copy();y=M[:,j].copy();M[:,i]=(c*x+b*y)%P;M[:,j]=(-z*b*x+c*y)%P
    def transform(op):
        B=np.eye(n,dtype=np.int64)
        for i,j,p,q in op:rot(B,i,j,F(p,q),sign)
        return B
    isom=transform(ops);_,__,op=data(n,group);U=transform(op);Ui=(s[:,None]*U.T*s[None,:])%P
    rem=plus[2:]+minus[2:];sg=tuple(sign[i] for i in rem);frames=[]
    wide=min(4,n//2);need=wide-2
    for k in range(nframe):
        rng=random.Random(271899+n*10127+k)
        Z=np.zeros((wide,n),np.int64)
        for i in range(2):Z[i,plus[i]]=Z[i,minus[i]]=1
        for i in range(need):Z[i+2,plus[i+2]]=1;Z[i+2,minus[i+2]]=(-1)**(i+k)
        for j in range(5*len(rem)):
            i,l=rng.sample(rem,2);rot(Z,i,l,F(rng.randint(1,3),rng.randint(4,7)),sign)
        frames.append(Z@isom%P@U%P)
    out=[]
    for t in sites:
        arr=[];den=pow(1+t*t,-1,P);c=(1-t*t)*den%P;b=2*t*den%P
        for Z in frames:
            V=Z.copy();V[:,0]=(c*Z[:,0]+b*Z[:,1])%P;V[:,1]=(-b*Z[:,0]+c*Z[:,1])%P;V=V@Ui%P
            assert not np.any((V*s)@V.T%P);arr.append(V)
        out.append(np.stack(arr))
    return out,s
def minors(frames,s,heights):
    B,wide,n=frames.shape;tab={}
    for h in set(heights):
        v=np.zeros((B,)+(n,)*h,np.int64)
        for c in combinations(range(n),h):
            det=np.zeros(B,np.int64)
            for perm in permutations(range(h)):
                a=np.ones(B,np.int64)
                for i,j in enumerate(perm):a=a*frames[:,i,c[j]]%P
                det+=(-1)**sum(x>y for j,y in enumerate(perm) for x in perm[:j])*a
            det=(det%P)**2%P*int(prod(s[i] for i in c))%P
            for ids in permutations(c):v[(slice(None),)+ids]=det
        tab[h]=v
    return tab
def contract(tab,edges):
    B,n=next(iter(tab.values())).shape[:2]
    factors=[]
    for pair,m in Counter(edges).items():
        val=tab[len(pair)]
        for _ in range(m-1):val=val*tab[len(pair)]%P
        factors.append((list(pair),val))
    constant=np.ones(B,np.int64);labels=sorted({i for e in edges for i in e})
    while labels:
        def joint(i):return sorted({k for ids,v in factors if i in ids for k in ids})
        i=min(labels,key=lambda x:(len(joint(x)),x));indices=joint(i);old=[];a=1
        for ids,val in factors:
            if i not in ids:old.append((ids,val));continue
            z=tuple(n if k in ids else 1 for k in indices)
            a=(a*val.reshape((B,)+z))%P
        val=a.sum(axis=indices.index(i)+1)%P;indices.remove(i);labels.remove(i)
        if indices:old.append((indices,val))
        else:constant=constant*val%P
        factors=old
    return constant
def triples():
    ans=[]
    for v in range(3,7):
        tri=(0,1,2);ee=list(combinations(range(v),2));seen=set()
        for ids in combinations_with_replacement(range(len(ee)),5):
            edges=tuple(ee[i] for i in ids);d=Counter(tri);d.update(x for e in edges for x in e)
            if min(d[i] for i in range(v))<2:continue
            if edges in seen:continue
            for a in permutations(range(3)):
                for b in permutations(range(3,v)):
                    per=a+b;seen.add(tuple(sorted(tuple(sorted(per[i] for i in e)) for e in edges)))
            ans.append((tri,)+edges)
    return ans
def run(save):
    raw=json.loads((ROOT.parent.parent/'loop'/'two-loop-A'/'work'/'A0022-orthogonal.json').read_bytes())['rows']
    ss=json.loads((ROOT/'scalar-ogr-sampling.json').read_bytes())['rows'];templates=triples();out=[];st=monotonic()
    for n in range(6,10):
        L=next(c for b,v,c in raw[str(n)]['fibre_branches'] if b==[2])
        row=next(x for x in ss if x['n']==n);start,group=row['sites'][0][:2];pts=[v[2] for v in row['sites']]
        nframe=(n-4)*(n-3)//2-1
        f,s=fixtures(n,start,group,pts,nframe+3);mat=[];partial=[]
        for t,Z in zip(pts,f):
            tb=minors(Z,s,(2,3));mat.extend(np.stack([contract(tb,e) for e in templates]).T.tolist())
            rank=int(nmod_mat(mat,P).rank());partial.append(rank)
            if rank==L:break
        assert rank<=L
        out.append(dict(n=n,label_dimension=L,ranks=partial,parameters=pts[:len(partial)],frames_per_site=nframe+3));print(n,L,partial,'seconds',round(monotonic()-st,1),flush=True)
    sources=(Path(__file__),ROOT/'scalar_ogr_sampling.py',ROOT/'scalar-ogr-sampling.json',ROOT.parent.parent/'loop'/'two-loop-A'/'work'/'A0022-orthogonal.json')
    z=dict(input_sha256={p.name:sha256(p.read_bytes()).hexdigest() for p in sources},templates=templates,rows=out,prime=P)
    if save:(ROOT/'flag-ogr-gram-quadratic.json').write_text(json.dumps(z,indent=2)+'\n',encoding='ascii')
if __name__=='__main__':run('--save' in sys.argv)
