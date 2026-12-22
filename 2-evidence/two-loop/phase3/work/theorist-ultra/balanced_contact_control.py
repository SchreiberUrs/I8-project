"""An ordered D^10 R F^8 contact and the Lorentz spin lift on an ordinary nine-wave balanced site."""
from balanced_planar_recoil import HERE,fields,Q,np,design,residue,zlist,H,exact_sample
from clebsch_killing_algebra import G,BAS,vec,sums
from charged_killing_born import ct,hc,wedge
from itertools import permutations,combinations
from random import Random
from functools import reduce
import json,sys
S=np.zeros((11,11),dtype=object)
for i in range(11):S[i,hc.r.dual(i)]=1
def ek(j):
    p=np.full(11,Q(0),dtype=object);p[j]=1;return p
def ext(v):return {1<<i:x for i,x in enumerate(v) if x}
def blade(*v):
    z={0:Q(1)}
    for a in v:z=ct.exterior(z,ext(a))
    return z
def action(A,form):
    out={}
    for m,c in form.items():
        z=blade(*(A[:,i] for i in range(11) if m>>i&1))
        out=sums((1,out),(c,z))
    return out
def con(v,F):
    return sums(*((c,G['formcontract'](F,hc.r.dual(i))) for i,c in enumerate(v) if c))
def endo(F):
    M=np.zeros((11,11),dtype=object)
    for mask,v in F.items():
        i,j=[i for i in range(11) if mask>>i&1];M[i,hc.r.dual(j)]+=v;M[j,hc.r.dual(i)]-=v
    return M
def geometry(i,table,merge):
    d=json.loads((HERE/'clebsch-regular-detector.json').read_bytes());rec=json.loads((HERE/'balanced-planar-recoil.json').read_bytes());A=np.array(rec['common_horizontal_SL4'],dtype=object)
    from fractions import Fraction
    B=np.eye(11,dtype=object);B[:4,:4]=A
    # A is unimodular; rounded inverse followed by an integer verification.
    Ai=np.rint(np.linalg.inv(np.array(A,dtype=float))).astype(np.int64)
    assert np.array_equal(A@Ai,np.eye(4,dtype=np.int64));B[5:9,5:9]=Ai.T
    g,_=d['support'][i];num=np.array(d['occupation_tables'][str(g)][table],np.int64).ravel().copy();num[merge]-=1;assert min(num)>=0
    P=[];C=[]
    for (h,f),k in zip(fields(d,i),num):
        for _ in range(k):
            P.append(B@np.array(tuple(h)+(Q(0),)*6,dtype=object));C.append(action(B,f))
    P+=[ek(4),-ek(4)-sum(P)];k=np.array([p[:5] for p in P],dtype=object);n=len(k)
    km=np.array([[residue(x) for x in row] for row in k],np.int64);_,_,jj,_,a,b,w,_=design(km)
    attempt=next((v[-1] for v in rec['exceptional_attempts'] if v[:3]==[i,table,merge]),0);z=np.array(zlist(n,attempt),dtype=object)
    x=np.array([[2*t-s4*v for t,v in zip(row[:4],H)] for row in k for s4 in [row[4]]],dtype=object);v=x[:,1:];u=jj[a];j=next(j for j in range(3) if j!=u and w[j]);y=np.zeros((n,3),dtype=object)
    for l,J in enumerate(jj):y[l,J]=Q(-z[l]**2-21*k[l,4]*x[l,0],v[l,J])
    t=np.zeros(3,dtype=object);t[j]=v[a,u];t[u]=-v[a,j];s=-y.sum(axis=0);r=t*Q(v[b]@s,v[b]@t);y[a]+=r;y[b]+=s-r
    beta=np.column_stack((21*k[:,4],y));beta=np.column_stack((beta,-(beta@H)/Q(2)))
    mats=[];gener=[]
    for j,p in enumerate(P):
        ix=next(j for j,x in enumerate(p[:5]) if x);cov=ek(5+ix)/Q(p[ix]);bb=np.array((Q(0),)*5+tuple(beta[j])+(Q(0),),dtype=object);c=bb+Q(z[j]**2,2)*cov
        assert not c@S@p
        U=z[j]*ek(10)+c;N=np.outer(U,cov@S)-np.outer(cov,U@S);M=np.eye(11,dtype=object)+N+(N@N)/Q(2)
        assert np.array_equal(M.T@S@M,S) and np.array_equal(M@p,p+z[j]*ek(10)+bb)
        mats.append(M);gener.append((U,cov))
    assert not any(sum(A@p for A,p in zip(mats,P)))
    for A,p in zip(mats,P):
        q=A@p;assert not q@S@q and not q@S@(ek(9)-ek(0)/Q(21)) and not q@S@(ek(4)+np.r_[H/np.array([Q(2)]*4,dtype=object),np.zeros(7,dtype=object)])
    return P,C,mats,gener
def trace_read(P,C,hard,metric,pre,attach,cycle,mod=0):
    ff=[ct.exterior(ext(p),c) for p,c in zip(P[:7],C)];q=[con(P[j],f) for j,f in zip(pre,ff)]
    R=endo(blade(*metric));total=0;vals=hard+[P[j] for j in attach]
    mats=[[endo(con(v,f)) for v in vals] for f in q]
    if mod:
        cv=lambda T:np.array([[residue(x) for x in row] for row in T],np.int64)
        R=cv(R);mats=[[cv(t) for t in row] for row in mats]
    for perm in permutations(range(4)):
        sel=perm+(4,5,6);A=[mat[j] for mat,j in zip(mats,sel)]+[R,R];x=A[cycle[0]]
        for j in cycle[1:]:
            x=x@A[j]
            if mod:x%=mod
        total+=(-1)**sum(a>b for j,a in enumerate(perm) for b in perm[j+1:])*np.trace(x)
    return total%mod if mod else total
def spinlift(g,ep):return sums((1,ep),(Q(1,2),G['slash'](blade(*g),ep)))
def spin_control(P,C,M,g):
    j=7;p=P[j];A=M[j];c=blade(ek(0),ek(1),ek(2));out=0
    for ghost in BAS:
        psi=G['q_even'](vec(p),ghost,{},c);want={}
        for l in range(11):
            spin={m:a for (v,m),a in psi.items() if v==l}
            if spin:
                rot=spinlift(g[j],spin)
                for b in range(11):
                    if A[b,l]:want=sums((1,want),(A[b,l],{(b,m):v for m,v in rot.items()}))
        actual=G['q_even'](vec(A@p),spinlift(g[j],ghost),{},action(A,c))
        assert actual==want,(ghost,next(iter(actual.items()),None),next(iter(want.items()),None))
        out+=bool(psi)
    return out
def strict_picker(P,C,hard,metric):
    prime=1000003
    pp=np.array([[residue(x) for x in p[:5]] for p in P],np.int64)
    X=np.array([[residue(x) for x in p[:5]] for p in hard],np.int64)
    v=np.array([residue(x) for x in metric[1][5:10]],np.int64)
    Z=[]
    for c in C:
        t=np.zeros((5,5,5),np.int64)
        for m,s in c.items():
            xx=[j-5 for j in range(5,10) if m>>j&1]
            for per in permutations(xx):t[per]=residue(s)*(-1)**sum(a>b for j,a in enumerate(per) for b in per[j+1:])
        Z.append(np.einsum('ka,abc->kbc',pp,t)%prime@pp.T%prime)
    from itertools import permutations as ps
    perm=list(ps(range(4)));sign=np.array([(-1)**sum(a>b for j,a in enumerate(y) for b in y[j+1:]) for y in perm],np.int64)
    def det(A):
        z=np.ones(24,np.int64)
        for j in range(4):z=z*np.array([A[j,q[j]] for q in perm],np.int64)%prime
        return int(z@sign)%prime
    def calc(pre,attach,cycle):
        seq=[j if j<7 else 8 for j in cycle];v8=pp@v%prime
        def directed(sg):
            z=1;rows=np.zeros((4,4),np.int64)
            for j,a in enumerate(cycle):
                k=seq[(j+sg)%9]
                if a>=7:z=z*int(v8[k])%prime
                else:
                    b=Z[a][pre[a],:,k]
                    if a<4:rows[a]=X@b%prime
                    else:z=z*int(pp[attach[a-4]]@b%prime)%prime
                if not z:return 0
            return z*det(rows)%prime
        return (directed(1)-directed(-1))%prime
    return calc
def run():
    i,t,m=213,9,0
    d=json.loads((HERE/'clebsch-regular-detector.json').read_bytes());g,_=d['support'][i];mult=np.asarray(d['occupation_tables'][str(g)][t]).ravel();m=int(np.flatnonzero(mult)[0])
    P,C,M,G0=geometry(i,t,m);F=[P[7],ek(0),ek(1),ek(2)];u=sum(c*ek(5+j) for j,c in enumerate((1,4,2,-3)));u=u-Q(u@S@P[8],P[8][4])*ek(9);R=[P[8],u];assert not u@S@P[8]
    print('all 32 free supersymmetry variations intertwine; nonzero',spin_control(P,C,M,G0),flush=True)
    rng=Random(33833);pick=strict_picker(P,C,F,R)
    for it in range(100000):
        pre=[rng.choice((7,7,8,8,*range(7))) for _ in range(7)];attach=[rng.randrange(9) for _ in range(3)];cycle=list(range(9));rng.shuffle(cycle)
        if (cycle.index(7)-cycle.index(8))%9 in (1,8):continue
        if not pick(pre,attach,cycle):continue
        x=trace_read(P,C,F,R,pre,attach,cycle);y=trace_read([a@p for a,p in zip(M,P)],[action(a,c) for a,c in zip(M,C)],[M[7]@v for v in F],[M[8]@v for v in R],pre,attach,cycle)
        assert x and x==y
        print('ensemble, table, merger',i,t,m,'try',it,'precontractions',pre,'extra labels',attach,'cycle',cycle,'common exact value',x,flush=True);return
    raise ArithmeticError('no nonzero ordered control')
if __name__=='__main__':run()



