"""Spin(7)-equivariant Tate differential in the specified four-soft multijet."""
from B5_soft_sparse_high import *
from B5_soft_clifford_modules import rr,inv
from collections import defaultdict,deque
import hashlib
Z0=(0,0,0);S=(1,1,1);T=(2,2,2);U=(3,3,3)
def msolve(A,Y):
    if not len(A.T):
        assert not np.any(Y%P)
        return np.zeros((0,Y.shape[1]),np.int64)
    _,cols,rows=rr(A,P);assert len(cols)==A.shape[1]
    X=inv(A[rows])@Y[rows]%P
    assert not np.any((A@X-Y)%P)
    return X
@cache
def words(n):
    ops=sops[3:];top=np.eye(8,dtype=np.int64)[7]
    if n==2:
        top=np.kron(top,top)
        ops=[np.kron(e,np.eye(8,dtype=np.int64))+np.kron(np.eye(8,dtype=np.int64),e) for e in ops]
    seeds=defaultdict(list);q=deque([((),tuple(n*i for i in S),top)])
    while q:
        word,wt,x=q.popleft()
        if not np.any(x):continue
        t=seeds[wt];cols=np.column_stack([v for _,v in t]+[x])
        if len(rr(cols,P)[1])<len(t)+1:continue
        t.append((word,x))
        for j,op in enumerate(ops):
            q.append((word+(j+3,),add(wt,roots[j+3]),op@x%P))
    assert sum(map(len,seeds.values()))==(35 if n==2 else 8)
    out=[]
    for j in range(8):
        e=np.eye(8,dtype=np.int64)[j];wt=tuple(W[j])
        if n==2:
            v=np.eye(8,dtype=np.int64)[7]
            e=(np.kron(e,v)+np.kron(v,e))*pow(2,-1,P)-int(B[j,7])*pow(8,-1,P)*B.ravel()
            wt=add(wt,S)
        ts=seeds[wt];co=msolve(np.column_stack([v for _,v in ts]),(e%P)[:,None]).ravel()
        out.append([(t,int(c)) for (t,_),c in zip(ts,co) if c])
    return out
def orbit(d,a,H,n):
    memo={(): (a,H)}
    def replay(word):
        if word not in memo:
            wt,y=replay(word[:-1]);op=word[-1]
            memo[word]=(add(wt,roots[op]),act(d,wt,op,y))
        return memo[word]
    return [sum(c*replay(t)[1] for t,c in row)%P for row in words(n)]
def components(d,degree,a):
    H=highest(d,a)
    if not H.shape[1]:return
    im=orbit(d,a,H,degree) if any(a) else None
    for i,k in enumerate(K):
        e=dest(d,i)
        if (k=='small' and e[i]>2) or (k=='zero' and e[i]>0):continue
        if degree==1 or a==T:
            high=act(d,a,7,H,i)
            low=sum(int(B[j,7^j])*act(d,add(W[7^j],S) if degree==2 else tuple(W[7^j]),j,im[7^j],i) for j in range(8))%P
            top=T if degree==1 else U
            lowwt=Z0 if degree==1 else S
            # Laplacian at degree two gives 2*sum, at degree three 4*sum.
            # Laplacian of f*z0 = 16*z0, of f*z1 = 20*z1.
            low=low*pow(8 if degree==1 else 5,-1,P)%P
            yield e,top,msolve(highest(e,top),high)
        else:
            low=act(d,a,7,H,i);lowwt=S
        yield e,lowwt,msolve(highest(e,lowwt),low)
weightlist={1:[S],2:[T,Z0],3:[U,S]}
def make(degree):
    def coords(g):
        keys=[(d,a) for d in configs(g) for a in weightlist[g]];h=0;out={}
        for d,a in keys:
            n=multiplicity(d,a);out[d,a]=slice(h,h+n);h+=n
        return out,h
    fr,n=coords(degree);to,m=coords(degree+1);A=np.zeros((m,n),np.int64)
    for (d,a),s in fr.items():
        for e,b,v in components(d,degree,a):A[to[e,b],s]=v
    return A
def main():
    A=make(1);print(A.shape,flush=True)
    D=make(2);print(D.shape,flush=True)
    assert not np.any((D@A)%P)
    ra=nmod_mat(A.tolist(),P).rank();rd=nmod_mat(D.tolist(),P).rank()
    print('P ranks H2-upper',P,ra,rd,len(A)-ra-rd,flush=True)
    for name,M in [('first',A),('second',D)]:
        _,cs,rs=rr(M,P)
        det=int(nmod_mat(M[np.ix_(rs,cs)].tolist(),P).det())
        print(name,'pivot det',det,'matrix sha256 little-endian uint16',hashlib.sha256(M.astype('<u2').tobytes()).hexdigest())
if __name__=='__main__':main()

