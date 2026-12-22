"""Normal Spin(3) positive even sectors of the crossed eight-plane Ward flag."""
from functools import cache
from math import lcm
from time import perf_counter
import json
import physical_gravitino_cut
import numpy as np
from A0012_physical_spin11 import primitive,primes
from A0013_pole_dimensions import weights,sym
from A0020_gale_terms import all_cases
from A0020_spin_factors import char,conjugate,dims
from A0013_angular_transfer import controls
def calc(keys,N,M,p,flip):
    rt=np.array([pow(primitive(N,p),i,p) for i in range(N)],dtype=np.int64)
    rz=np.array([pow(primitive(M,p),i,p) for i in range(M)],dtype=np.int64)
    if flip:
        x=np.arange(1,(N+1)//2);b=len(x);T=np.vstack((np.ones(b,dtype=np.int64),-np.ones(b,dtype=np.int64),rt[x],rt[-x]))
        wt=(1-rt[2*x%N])*(1-rt[-2*x%N])%p;order=N
    else:
        x,y=np.array([(i,j) for i in range(1,(N+1)//2) for j in range(1,(N+1)//2)],dtype=np.int64).T;b=len(x)
        T=rt[np.array([x+y,x-y,-x+y,-x-y])%N];wt=(1-rt[2*x%N])*(1-rt[-2*x%N])%p*(1-rt[2*y%N])%p*(1-rt[-2*y%N])%p;order=N*N
    z=np.arange((M+1)//2);num=len(z)+1;iv=pow(2,-1,N)
    if flip:
        e=np.zeros((9,b,num),dtype=np.int64);e[0]=1
        power={}
        for k in range(1,9):
            a=np.zeros((b,num),dtype=np.int64)
            if k%2==0:
                u=2*(rt[k*iv*x%N]+rt[-k*iv*x%N])%p
                a[:,:-1]=u[:,None]*(rz[k*z%M]+rz[-k*z%M])[None,:]%p
                a[:,-1]=u*2*(-1)**(k//2)%p
            power[k]=a
            for j in range(1,k+1):e[k]+=(-1)**(j-1)*(power[j]*e[k-j]%p)
            e[k]=e[k]%p*pow(k,-1,p)%p
        e=e.reshape(9,b*num)
    else:
        S=rt[np.array([x,-x,y,-y])%N]
        F=(S[:,None,:,None]*rz[np.array([z,-z])%M][None,:,None,:]%p).reshape(8,b*len(z))
        e=np.zeros((9,b,num),dtype=np.int64);e[:,:,:-1]=weights(F,8,p).reshape(9,b,len(z))
        e[::2,:,-1]=weights(S*S%p,4,p);e=e.reshape(9,b*num)
    fc=char(np.vstack((e,np.full((1,b*num),p,dtype=np.int64))))
    hv=sym(T%p,16,p);vc=char(np.vstack((hv,np.full((1,b),p,dtype=np.int64))))
    axial=((1+(z!=0).astype(int))*(rz[2*z%M]+rz[-2*z%M]-1))%p
    @cache
    def internal(mu):
        z=fc(mu).reshape(b,num);return ((z[:,:-1]@axial+M*z[:,-1])%p)*wt%p
    return np.array([int(np.sum(internal(mu)*vc(nu)%p))%p for mu,nu in keys],dtype=np.int64)*pow(2*order*M,-1,p)%p
def main():
    st=perf_counter();keys=sorted({(mu,nu) for n,j,m,mu,nu in all_cases()})
    B=max(dims(conjugate(mu),8)*dims(nu,4) for mu,nu in keys);rows=[];logs=[]
    for f in (0,1):
        R=np.zeros(len(keys),dtype=object);q=1;logs1=[]
        for p in primes(lcm(29,23)):
            controls();ts=perf_counter();u=calc(keys,29,23,p,f)
            R+=q*((u.astype(object)-R)*pow(q,-1,p)%p);q*=p;logs1.append([p,perf_counter()-ts])
            if q>2*B:break
        for i,x in enumerate(R):
            if 2*x>q:R[i]-=q
            assert abs(R[i])<=B
        pp=next(primes(lcm(31,29)));assert np.array_equal(R%pp,calc(keys,31,29,pp,f))
        rows.append(R);logs.append(dict(modulus=str(q),primes_seconds=logs1,second=[31,29,pp]))
    assert all(a>=abs(b) and not(a+b)%2 for a,b in zip(*rows))
    print(json.dumps(dict(bound=str(B),grid=[29,23],runs=logs,
        rows=[[list(mu),list(nu),int(a),int(b),int((a+b)//2)] for (mu,nu),a,b in zip(keys,*rows)],seconds=perf_counter()-st),indent=2))
if __name__=='__main__':main()
