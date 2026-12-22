"""Common subexpressions of the released tensor plans, evaluated on a truncated shear jet."""
from first_shear_orders import plan_function,upper_graphs,source_graphs,np
from functools import cache
from collections import Counter
from time import monotonic
@cache
def graph():
    nodes=[];ix={};degree=[];size=[]
    def get(q,d,s):
        if q not in ix:ix[q]=len(nodes);nodes.append(q);degree.append(d);size.append(s)
        return ix[q]
    def output(g,t):
        deg,d,ops,_=plan_function()(tuple(g))
        v=[get(('T',j),j,4**(j+2)) for j in deg]+[get((t,d),d,4**d)]
        for i,j,pi,pj,n,m,k,r in ops:
            q=('mul',v[i],v[j],(0,)+tuple(i+1 for i in pi),(0,)+tuple(i+1 for i in pj),n,m,k,r)
            v.append(get(q,degree[v[i]]+degree[v[j]],4**r))
        return v[-1]
    A=[output(g,'E') for g in upper_graphs().reshape(-1,12)]
    S,W=source_graphs();L=[output(S[0][:4],j) for j in range(6)]
    R=[(w,[output([i-3 for i in g[4:]],j) for j in range(6)]) for w,g in zip(W,S) if w]
    keep=set(A+L+[q for w,h in R for q in h]);uses=Counter(i for q in nodes if q[0]=='mul' for i in q[1:3]);peak=0;now=0;cnt=uses.copy()
    for i,q in enumerate(nodes):
        now+=size[i];peak=max(peak,now)
        if q[0]=='mul':
            for j in q[1:3]:
                cnt[j]-=1
                if not cnt[j] and j not in keep:now-=size[j]
    return nodes,A,L,R,keep,uses,peak
def evaluate(D,p=1009,splits=None,proper_roots=None):
    from clebsch_jet_probe import pairs,sgn,dual,dense,inds
    n=D[0].shape[1];M=len(D[0]);nodes,A,L,R,keep,uses,peak=graph();count=uses.copy();cache={}
    if splits is None:splits=[[(j,r-j) for j in range(r+1)] for r in range(M)]
    for i,q in enumerate(nodes):
        if q[0]=='mul':
            _,i0,i1,pi,pj,ni,mi,ki,rank=q
            x=cache[i0].transpose(pi).reshape(M,n,ni,mi);y=cache[i1].transpose(pj).reshape(M,n,mi,ki)
            assert M*mi*(p-1)**2<2**53
            z=np.asarray([sum(x[j]@y[k] for j,k in splits[r])%p for r in range(M)]).reshape((M,n)+(4,)*rank)
            for j in (i0,i1):
                count[j]-=1
                if not count[j] and j not in keep:del cache[j]
        else:
            t,d=q;v=D[d]
            if t=='T':
                z=np.zeros((M,n,4,4)+(4,)*d)
                for j,(a,b) in enumerate(pairs):
                    w=dense(v[:,:,:,j].reshape(M*n,len(inds(d))),d).reshape((M,n)+(4,)*d)
                    z[:,:,a,b]=w;z[:,:,b,a]=(-w)%p
            elif t=='E' and proper_roots is not None:
                z=proper_roots[d]
            elif t=='E':
                f=D[0][:,:,0,:]
                z=np.asarray([dense(-sum(np.einsum('nsi,ni->ns',v[j],f[k][:,dual]*sgn) for j,k in splits[r])%p,d) for r in range(M)],dtype=float)
            else:z=dense(v[:,:,:,t].reshape(M*n,len(inds(d))),d).reshape((M,n)+(4,)*d).astype(float)
        cache[i]=z
    Z=np.stack([cache[i] for i in A],axis=-1).astype(np.int64)
    left=np.stack([cache[i] for i in L],axis=-1).astype(np.int64);Y=np.zeros((M,n),np.int64)
    for w,ix in R:
        h=np.stack([cache[i] for i in ix],axis=-1).astype(np.int64)
        for r in range(M):
            a=sum((left[j]*h[k][:,dual]*sgn).sum(axis=1) for j,k in splits[r])%p
            Y[r]=(Y[r]+(w%p)*a)%p
    return Z,Y
if __name__=='__main__':
    from first_shear_orders import pars,raw,evaluate as old
    print('DAG nodes',len(graph()[0]),'peak entries per batch and shear coefficient',graph()[-1])
    d=raw([pars(i,(2,3),False) for i in range(9)],2);t=monotonic();z,y=evaluate(d);t1=monotonic();a,b=old(d)
    assert np.array_equal(a,z) and np.array_equal(y,b*80%1009)
    print('exact agreement on binary and independent source; DAG, prior seconds',t1-t,monotonic()-t1)
