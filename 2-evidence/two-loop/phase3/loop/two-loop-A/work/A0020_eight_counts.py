"""Closed nine-plane contact bounds on the generic eight-span.

The four symmetric scalar slots require r powers of their own momentum.
Use the four components of the eight-span stabilizer inside SO(11).
"""
from itertools import combinations
from time import perf_counter
from pathlib import Path
import json,sys
import physical_gravitino_cut
import numpy as np
from A0012_physical_spin11 import primitive,primes
from A0013_pole_dimensions import weights,sym
from A0013_angular_transfer import controls
from A0019_four_scalar_counts import conv
from A0019_scalar_symmetry import graded_powers,shifted
ROOT=Path(__file__).resolve().parent
D=20
CASES=[(a,c,s) for a in range(6) for c in range(6-a) for s in range(0,6-a-c,2) if a+c+s>=2]

def evaluate(N,M,p,parity,softs):
    tang,norm=parity
    rank=4-tang
    rt=np.array([pow(primitive(N,p),i,p) for i in range(N)],dtype=np.int64)
    nr=np.array([pow(primitive(M,p),i,p) for i in range(M)],dtype=np.int64) if M>1 else np.ones(1,dtype=np.int64)
    grid=np.array([(*x,z) for x in combinations(range(tang,(N+1)//2),rank) for z in range((M+1)//2)],dtype=np.int16)
    out=np.zeros((len(softs),len(CASES)),dtype=np.int64)
    for off in range(0,len(grid),640):
        controls();v=grid[off:off+640].astype(np.int64).T;X=v[:rank];z=v[-1];b=len(z)
        wt=(1+(z!=0)).astype(np.int64)
        if not tang:wt=wt*(1+np.all(X!=0,axis=0))%p
        for i,x in enumerate(X):
            for y in ([2*x] if tang else [])+[x+a for a in X[:i]]+[x-a for a in X[:i]]:
                wt=wt*(1-rt[y%N])%p*(1-rt[-y%N])%p
        ex=np.vstack((X,-X));fields=[{} for _ in range(3)];letter={}
        for k in range(1,6):
            n=D//k;T=rt[k*ex%N];eps=(-1)**k;o=np.ones(b,dtype=np.int64)
            if tang:T=np.vstack((T,o,eps*o))
            pair=np.vstack((o,eps*o)) if norm else np.vstack((nr[k*z%M],nr[-k*z%M]))
            A=np.vstack((o*(eps if tang^norm else 1),pair));ev=np.vstack((T,A));V=ev.sum(axis=0)%p
            E=weights(ev,3,p);Et=weights(T,3,p);En=weights(A,3,p);h=sym(T,n+3,p)
            h1,h2,h3,h4,h5=(shifted(h,j,n) for j in range(1,6));K=(h[:n+1]-h2)%p
            letter[k]=K
            metric=(K*((V*V-E[2])%p)+h3*V-h[1:n+2]*V)%p;metric[0]=(metric[0]+Et[2])%p
            form=np.zeros_like(K)
            for j in range(4):
                for i in range(j+1):form+=(-1)**i*(h[i:i+n+1]*Et[j-i]%p)*En[3-j]
            form=(form-h2*E[3]+h3*E[2]-h4*V+h5)%p
            if not tang and not norm:spin=(nr[k*z*pow(2,-1,M)%M]+nr[-k*z*pow(2,-1,M)%M])%p
            else:
                spin=o*(0 if k%2 else 2*(-1)**(k//2))
                if tang:
                    spin=spin*(2 if norm else (nr[k*z*pow(2,-1,M)%M]+nr[-k*z*pow(2,-1,M)%M]))%p
            for x in X:
                pos=k*x*pow(2,-1,N);spin=spin*(rt[pos%N]+rt[-pos%N])%p
            psi=((h[:n+1]-h1)*V+h2-h[1:n+2])%p*spin*((-1)**(k+1))%p
            for table,tr in zip(fields,(metric,form,psi)):table[k]=tr
            if k==1:det=weights(T,8,p)
        H,C,S=[graded_powers(f,5,p) for f in fields]
        y=S.copy()
        for i in range(1,9):y[:,i:]+=(-1)**i*det[i]*S[:,:D+1-i]
        y%=p;families={}
        for _,c,s in CASES:
            if (c,s) not in families:families[c,s]=conv(C[c],y[s],p)
        for j,minimum in enumerate(softs):
            mat={k:a.copy() for k,a in letter.items()}
            for a in mat.values():a[:minimum]=0
            marked=graded_powers(mat,4,p)[4]
            Z=[conv(marked,a,p) for a in H]
            for i,(a,c,s) in enumerate(CASES):
                deg=D-s//2
                v=(Z[a][:deg+1]*families[c,s][deg::-1]).sum(axis=0)%p
                out[j,i]+=int((v*wt%p).sum())%p
    return out%p*pow(N**rank*M,-1,p)%p

def main():
    mode=sys.argv[1];parity=tuple(map(int,mode));assert len(parity)==2
    st=perf_counter();N=45;M=1 if parity[1] else 17
    # Unrestricted connected coefficient bound from the spin-zero scalar
    # four-jet tensor space without conservation or little-group projection.
    from math import comb
    bound=max(748**sum(x)*comb(8*(4+sum(x))+20,20) for x in CASES)
    if parity!=(0,0):
        d=json.loads((ROOT/'A0020-eight-00.json').read_bytes())
        bound=max(max(z[3:]) for z in d['rows'])
    mods=[0,1,2];R=np.zeros((len(mods),len(CASES)),dtype=object);q=1;ps=[]
    for p in primes(N*M):
        t=perf_counter();v=evaluate(N,M,p,parity,mods)
        R+=q*((v.astype(object)-R)*pow(q,-1,p)%p);q*=p;ps.append([p,perf_counter()-t])
        if q>2*bound:break
    for ix in np.ndindex(R.shape):
        if 2*R[ix]>q:R[ix]-=q
        assert abs(R[ix])<=bound
    N1=N+2;M1=1 if parity[1] else M+2;pp=next(primes(N1*M1))
    assert np.array_equal(evaluate(N1,M1,pp,parity,mods),R%pp)
    levels={n:[sum(int(v) for x,v in zip(CASES,row) if sum(x)==n-4) for row in R] for n in range(6,10)}
    print(json.dumps(dict(parity=parity,degree_minima=mods,grid=[N,M],second=[N1,M1,pp],
        bound=str(bound),modulus=str(q),primes_seconds=ps,by_grade=levels,
        rows=[[*x,*map(int,R[:,i])] for i,x in enumerate(CASES)],seconds=perf_counter()-st),indent=2))
if __name__=='__main__':main()
