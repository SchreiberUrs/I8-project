"""Crossed scalar label invariants as six-edge Gram graphs on ordinary three-plane momenta."""
from five_ray_ward_sites import *
from itertools import permutations,product
from functools import cache
from collections import Counter
import numpy as np
@cache
def graphs():
    answer=[]
    for v in range(2,7):
        pairs=tuple(combinations(range(v),2));seen=set()
        for edges in combinations_with_replacement(range(len(pairs)),6):
            d=[0]*v
            for e in edges:
                a,b=pairs[e];d[a]+=1;d[b]+=1
            if min(d)<2 or sorted(d)!=d:continue
            if edges in seen:continue
            old={p:i for i,p in enumerate(pairs)}
            eq=[a for a in permutations(range(v)) if tuple(d[j] for j in a)==tuple(d)]
            perms={tuple(sorted(old[tuple(sorted((a[pairs[e][0]],a[pairs[e][1]])))] for e in edges)) for a in eq}
            seen.update(perms);answer.append(tuple(pairs[e] for e in min(perms)))
    return answer

def hom(G,edges):
    n=len(G);labels=sorted({i for xy in edges for i in xy})
    factors=[]
    for pair,m in Counter(edges).items():
        v=G.copy()
        for _ in range(m-1):v=v*G%P
        factors.append((list(pair),v))
    constant=1
    while labels:
        def joint(i):return sorted({k for ids,v in factors if i in ids for k in ids})
        i=min(labels,key=lambda x:(len(joint(x)),x));indices=joint(i)
        old=[];val=1
        for ids,v in factors:
            if i not in ids:old.append((ids,v));continue
            # All factor indices are sorted.
            sh=tuple(n if k in ids else 1 for k in indices);val=(val*v.reshape(sh))%P
        val=val.sum(axis=indices.index(i))%P;indices.remove(i);labels.remove(i)
        if indices:old.append((indices,val))
        else:constant=int(constant*int(val)%P)
        factors=old
    return constant
def data(n,seed):
    sign=(1,)*(n-n//2)+(-1,)*(n//2);a,ops=sample(seed,n,sign)
    return np.array([[mod(x) for x in row] for row in a],np.int64),np.array(sign,np.int64),ops
def gram(a,s):
    b=(a[0,:,None]*a[1,None,:]-a[1,:,None]*a[0,None,:])%P
    return (b*b%P)*(s[:,None]*s[None,:])%P
def regular(G):
    n=len(G);masses=[0]*(1<<n)
    for x in range(1,1<<n):
        b=x&-x;i=b.bit_length()-1;rem=x^b
        masses[x]=(masses[rem]+sum(int(G[i,j]) for j in range(n) if rem>>j&1))%P
        if 2<=x.bit_count()<=n-2 and not masses[x]:return False
    return True
def orbit(n,start,group):
    a,s,ops=data(n,start);_,__,op=data(n,group);nfo=np.eye(n,dtype=np.int64)
    for i,j,p,q in op:
        t=p*pow(q,-1,P)%P;z=int(s[i]*s[j]);d=pow(int(1+z*t*t)%P,-1,P);c=(1-z*t*t)*d%P;v=2*t*d%P
        x=nfo[:,i].copy();y=nfo[:,j].copy()
        nfo[:,i]=(c*x+v*y)%P;nfo[:,j]=(-z*v*x+c*y)%P
    inv=(s[:,None]*nfo.T*s[None,:])%P;assert np.array_equal(nfo@inv%P,np.eye(n,dtype=np.int64))
    left=a@nfo%P
    for t in range(2,62):
        den=pow(1+t*t,-1,P);c=(1-t*t)*den%P;w=2*t*den%P
        aa=left.copy();aa[:,0]=(c*left[:,0]+w*left[:,1])%P;aa[:,1]=(-w*left[:,0]+c*left[:,1])%P
        yield t,aa@inv%P,s
def run(save):
    controls={4:2,5:4,6:10,7:14,8:20,9:22};gg=graphs();rows=[]
    for n,L in controls.items():
        basis={};picked=[];trials=[]
        for old in range(10):
            start=8047+31*n+79*old;group=2637+73*n+277*old;before=len(basis);tested=0
            for t,a,s in orbit(n,start,group):
                G=gram(a,s);assert not np.any(G.sum(axis=0)%P)
                if not regular(G):continue
                vals=[hom(G,e) for e in gg];tested+=1
                if pivot(basis,vals):picked.append([start,group,t,vals])
                if len(basis)==L or tested==25:break
            trials.append([start,group,tested,len(basis)-before])
            if len(basis)==L:break
        assert len(basis)==L
        rows.append(dict(n=n,crossed_dimension=L,sites=picked,trial_orbits=trials,pivots=sorted(basis)))
        print(n,L,trials,flush=True)
    source=ROOT.parent.parent/'loop'/'two-loop-A'/'work'/'A0022-orthogonal.json'
    local=json.loads(source.read_bytes())['rows']
    if any(v['n']>=5 for v in rows):
        for x in rows:
            if x['n']>=5:assert next(c for b,m,c in local[str(x['n'])]['fibre_branches'] if not b)==x['crossed_dimension']
    pins={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),ROOT/'five_ray_ward_sites.py',source)}
    z=dict(input_sha256=pins,prime=P,graphs=gg,rows=rows)
    if save:(ROOT/'scalar-ogr-sampling.json').write_text(json.dumps(z,indent=2)+'\n',encoding='ascii')
    print('Gram multigraphs',len(gg))
if __name__=='__main__':run('--save' in sys.argv)
