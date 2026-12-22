"""Modular pivot selection on the actual conditional Gaussian direction functional.
Each selected word is independently replayed using exact integer momentum jets.
"""
from A0012_conditional_split import *
from random import Random
@cache
def fjet(mask,i,q,v):
    hs,pol,ferm,S=raw_fields(1)
    k=add(q,*[h for j,h in enumerate(hs) if mask>>j&1])
    u=add(k,hs[i]);spin=sum(mask>>j&1 for j in ferm)%2
    if i in ferm:
        x,y=(scale(-1,u),scale(-1,v)) if spin else (k,v)
        J=[mod(dC(t).T@S[i]) for t in (x,y)]
        if not spin:J=[t.T for t in J]
        spin=not spin
    elif spin:J=[mod(S[i])]
    else:J=[CS(pol[i],t,hs[i]) for t in (k,v)]
    H=[N(u),N(v)] if spin else [free()[0]]
    F=mpoly(H,J)
    return F
def mpoly(A,B):
    v=[None]*min(3,len(A)+len(B)-1)
    for i,x in enumerate(A):
        if x is None:continue
        for j,y in enumerate(B[:3-i]):
            if y is not None:
                z=mm(x,y)
                if z.nnz:v[i+j]=mod(z+v[i+j]) if v[i+j] is not None else z
    return v
def fastB(q,v,a,b):
    z=[None]*3
    for i in range(11):
        for j in range(i,11):
            co=q[i]*q[j],q[i]*v[j]+v[i]*q[j],v[i]*v[j]
            if not any(co):continue
            A,B=bubble(i,j);G=-a*A+b*B
            for d,c in enumerate(co):
                if c:z[d]=c*G if z[d] is None else z[d]+c*G
    return [mod(t.T) if t is not None else None for t in z]
def evaluate(path,q,v,B):
    M=[free()[0]];m=0
    for i in path:
        M=mpoly(fjet(m,i,q,v),M);m|=1<<i
        if not any(x is not None for x in M):break
    return sum(int(z.multiply(B[2-j]).sum()) for j,z in enumerate(M) if z is not None and B[2-j] is not None)%P
def select(cap):
    rng=Random(523);q=(1,3,-2,1,2)+(0,)*6
    directions=[(add(unit(11,i),scale(s,unit(11,5+i))),s) for i in range(5) for s in (-1,1)]+[(unit(11,10),2)]
    B=[fastB(q,v,3,2) for v,w in directions];found=[];anydirection=0
    for n in range(cap):
        path=list(range(10));rng.shuffle(path)
        # Evaluate the least costly pure spectator first when choosing pivots.
        vals=[evaluate(path,q,v,Z) for (v,w),Z in zip(directions,B)]
        anydirection+=any(vals);tot=sum(w*x for (v,w),x in zip(directions,vals))%P
        if tot:
            found.append([path,tot])
            if len(found)==2:break
        if (n+1)%16==0:fjet.cache_clear()
    return dict(checked=n+1,nonzero_directional=anydirection,pivots=found,probing_q=q,weights=[3,2])
if __name__=='__main__':
    start=perf_counter();z=select(int(sys.argv[1]) if len(sys.argv)>1 else 100);z['seconds']=perf_counter()-start
    print(json.dumps(z,indent=2))

