"""Bidirectional polynomial numerator contraction, checked on every coefficient of the calibrated CS and FP tensors."""
from functools import cache
from itertools import combinations
from math import comb,prod
from time import perf_counter
import json,sys
from A0013_angular_transfer import controls
from A0012_multiray_period import algebra,shifts,dtype
from A0012_multiray_cs import parity,bits,longtrace
from A0012_multiray_fp import right
from A0019_primitive_price import load
from flint import fmpz_mpoly_ctx

def physical(k,p,states):
    N=k+1;dim=8-N;sg=tuple(dtype(k))+(1,);pos=3-sg.count(1);signs=sg+(1,)*pos+(-1,)*(dim-pos)
    B=fmpz_mpoly_ctx.get(tuple('x'+str(i) for i in range(k))+('u',));x=B.gens();zero=B.constant(0);one=B.constant(1)
    diag=[prod(s for j,s in enumerate(signs) if m>>j&1) for m in range(256)]
    steps=[]
    for q,v in zip(states,p):
        q=tuple(y+t for y,t in zip(x,(*q,0)));v=(*v,0)
        steps.append([(1<<i|1<<j,z) for i,j in combinations(range(N),2) for z in [q[i]*v[j]-q[j]*v[i]] if z])
    def half(init,ls,reverse):
        L={i:{i:one} for i in init}
        for W in ls:
            new={}
            for i,row in L.items():
                for h,b in W:
                    if i&h:continue
                    j=255^(i|h)
                    c=parity(h,j)*parity(h|j,i)*diag[i] if reverse else parity(h,i)*parity(h|i,j)*diag[j]
                    b=b if c==1 else -b;dest=new.setdefault(j,{})
                    for a,v in row.items():dest[a]=dest.get(a,zero)+b*v
            L=new
        return L
    size=len(steps)//2;T=zero;TE=zero;terms=0
    for z in range(min(3,dim)+1):
        if not 0<=3-z<=N or not 0<=3-(dim-z)<=N:continue
        Z=bits(range(N,N+z));init=[bits(j)|Z for j in combinations(range(N),3-z)]
        A=half(init,steps[:size],False);D=half(init,reversed(steps[size:]),True);tr=zero
        for j,u in A.items():
            v=D.get(j,{})
            for i in u.keys()&v.keys():
                tr+=u[i]*v[i];terms+=1
        T+=comb(dim,z)*tr
        if z:TE+=comb(dim-1,z-1)*tr
    R=algebra(k)[0]
    def convert(a):
        d={}
        for e,v in a.terms():
            e=tuple(map(int,e));assert not e[-1]%2
            d[e[:-1]+(0,e[-1]//2)]=int(v)
        return R.from_dict(d)
    return convert(T),convert(TE),terms

def ghost(k,p,states,both):
    R,x,B,O=algebra(k);zero=R.constant(0);one=R.constant(1);norm=tuple(dtype(k))+(B,O);steps=[]
    for i,(v,shift) in enumerate(zip(p,states[1:])):
        s=1 if i%2 else -1
        steps.extend(((*v,0,0),tuple(s*(j+y) for j,y in zip(x,shift))+(1,s)))
    def half(actions):
        v={0:one}
        for a in actions:v=right(v,a,norm,zero)
        return v
    if not both:return half(steps)[0]
    h=len(steps)//2;A=half(steps[:h]);C=half(steps[h:]);Z=zero
    for m in A.keys()&C.keys():
        j=m.bit_count();sg=(-1)**(j*(j-1)//2)
        Z+=sg*prod(q for i,q in enumerate(norm) if m>>i&1)*A[m]*C[m]
    return Z
def run(row,k):
    n=row['valence'];R,x,B,O=algebra(k);p=row['p'];s=shifts(p);sg=dtype(k);q2=sum((a*z*z for a,z in zip(sg,x)),B+O)
    st=perf_counter();a,b=longtrace(k,p,s);old=[q2*q2*a,q2*a,q2*b];p0=perf_counter()-st
    st=perf_counter();f=ghost(k,p,s,False);oldg=[q2*q2*f,q2*f];g0=perf_counter()-st
    st=perf_counter();u,v,m=physical(k,p,s);new=[q2*q2*u,q2*u,q2*v];pn=perf_counter()-st
    st=perf_counter();t=ghost(k,p,s,True);newg=[q2*q2*t,q2*t];gn=perf_counter()-st
    assert old==new and oldg==newg
    from hashlib import sha256
    dig=sha256()
    for f in new+newg:dig.update(str(f).encode())
    return dict(rank=k,valence=n,physical_final_products=m,complete_source_sizes=[len(q) for q in new+newg],
        polynomial_digest=dig.hexdigest(),serial_physical_seconds=p0,serial_ghost_seconds=g0,balanced_physical_seconds=pn,balanced_ghost_seconds=gn,
        signed_pole_pair=row.get('provenance'))
def main():
    from A0012_multiray_period import inputs as origin
    rows=[];st=perf_counter();stages=sys.argv[1:]
    for k in map(int,stages):
        for n in (6,8,10):
            if k>=n:continue
            if k==6 and n==10:p=origin(k);resume=load('A0021-pooled-period')['rows'][-1]
            else:
                from random import Random
                R=Random(8791+31*n+k)
                while True:
                    p=[tuple(int(i==j) for j in range(k)) for i in range(k)]
                    p.extend(tuple(R.randrange(-3,4) for i in range(k)) for h in range(n-1-k));p.append(tuple(-sum(v[j] for v in p) for j in range(k)))
                    if all(any(z) for z in p):
                        try:shifts(p);break
                        except AssertionError:pass
                resume=next((q for q in load({3:'A0022-rank-three-period',4:'A0021-rank4-period',5:'A0021-rank5-period',6:'A0021-pooled-period'}[k])['rows'] if q['valence']==n and q['tangent_rank']==k),{})
                if k==4 and n==10:p=origin(k)
            controls();rows.append(run(dict(valence=n,p=p,provenance=resume.get('strict_and_normal')),k))
    print(json.dumps(dict(rows=rows,seconds=perf_counter()-st,scope='Equality of full source polynomials before the unchanged Gaussian and projective functional, with timing on the same input and same process. Splits any trace into two open arcs, using the transposed right path for an exterior Hodge chain and the diagonal Clifford scalar pairing for an FP chain.'),indent=2))
if __name__=='__main__':main()
