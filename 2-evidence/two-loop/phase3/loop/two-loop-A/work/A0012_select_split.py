"""Use a single prime only to select nonzero rank-one split numerators for exact replay."""
from A0012_conditional_split import *
from random import Random
def select(limit):
    rng=Random(11701);k,l=[tuple(rng.randrange(-2,3) for _ in range(11)) for _ in range(2)]
    q=scale(-1,add(k,l));C=free()[0]
    R=sum((x*openR(i) for i,x in enumerate(l) if x),csr_matrix((165*352,352),dtype=np.int64))
    T=sum((x*openT(i) for i,x in enumerate(k) if x),csr_matrix((165,352),dtype=np.int64))
    L=sum(((q[i]*k[j]-q[j]*k[i])*openL(i,j) for i in range(11) for j in range(i+1,11) if q[i]*k[j]!=q[j]*k[i]),csr_matrix((165**2,165),dtype=np.int64))
    end=mod(((L@T).reshape((165,165*352)).tocsr()@R).T)
    hs,pol,ferm,S=raw_fields(1)
    @cache
    def jet(m,i):
        v=add(q,*[hs[j] for j in range(10) if m>>j&1]);spin=sum(m>>j&1 for j in ferm)%2
        u=add(v,hs[i])
        if i in ferm:
            H=dC(scale(-1,u) if spin else v).T@S[i]
            if not spin:H=H.T
            spin=not spin
        elif spin:H=S[i]
        else:H=CS(pol[i],v,hs[i])
        return mm(N(u) if spin else C,mod(H))
    out=[]
    for n in range(limit):
        path=list(range(10));rng.shuffle(path);M=C;m=0
        for i in path:
            M=mm(jet(m,i),M);m|=1<<i
            if not M.nnz:break
        if M.shape==end.shape:
            s=int(M.multiply(end).sum())%P
            if s:
                out.append((path,s))
                if len(out)>=6:break
    return out,n+1
if __name__=='__main__':
    t=perf_counter();a,n=select(512);print(json.dumps(dict(nonzero=a,tries=n,seconds=perf_counter()-t)))

