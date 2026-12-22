"""Exact (multi-modular + CRT) version of g12_superspace_rank.py, memory-light (slices over leg-0 state).
All inputs are integers (integer momenta; integer screen vector ntilde with ntilde^2=E^2).  The orthonormal
state weights 1 and 1/E^2 are scaled by E^2 to integers; final sums divided by prod E^2.
Float64 BLAS on residues mod p<2^20 with inner dimension <=165 is exact (<2^48); final products in int64.
CRT over 5 primes with a stability check (4 primes must already agree)."""
import numpy as np, json, sys, time
from fractions import Fraction as F
exec(open(__file__.replace('g12_superspace_exact.py','g12_superspace_rank.py')).read().split("if __name__=='__main__':")[0])
PR=[1048573,1048571,1048559,1048549,1048517]
def modp(a,p): return np.mod(a,p)
def run_mod(quartet,p):
    legs=[leg_states(q) for q in quartet]; N=84
    E2=[q[0]**2 for q in quartet]
    W=[np.round(w*E2[k]).astype(np.int64) for k,(_,w) in enumerate(legs)]
    inv9=pow(9,-1,p)
    fams={}
    for pr in pairings:
        for (i,j) in pr:
            b,T,U,trT=pair_families(legs[i][0],legs[j][0])
            assert np.allclose(b,np.round(b)) and np.allclose(T,np.round(T)) and np.allclose(U,np.round(U))
            A_X=modp(np.round(b)[None],p)
            A_Y=modp(np.round(T).reshape(dim*dim,N,N),p)
            cY=modp((eta[:,None]*eta[None,:]).reshape(-1),p)
            A_Z=modp(np.round(U),p); cZ=modp(etaI8,p)
            fams[(i,j)]={'X':(A_X,np.ones(1)),'Y':(A_Y,cY),'Z':(A_Z,cZ),'tr':modp(np.round(trT),p)}
    def msq(v): return -v[0]**2+v[1]**2+v[2]**2
    P=[np.array(q) for q in quartet]
    s=-msq(P[0]+P[1]); t=-msq(P[0]+P[2]); u=-msq(P[0]+P[3])
    chw={pairings[0]:int(t*u%p), pairings[1]:int(s*u%p), pairings[2]:int(s*t%p)}
    w123=np.einsum('a,b,c->abc',W[1],W[2],W[3]).astype(np.int64)
    acc={k:0 for k in [(a,b) for a in 'XYZ' for b in ('metric','form')]}
    def slice_(kind,pr,n0):
        (i0,j),(k,l)=pr; assert i0==0
        A1,c=fams[(0,j)][kind]; A2,_=fams[(k,l)][kind]
        L=np.mod(A1[:,n0,:]*c[:,None],p)                        # alpha x N_j, entries < p
        S=(L.T@A2.reshape(A2.shape[0],-1)).astype(np.int64)     # exact: < 165*p^2 < 2^48
        if kind=='Y':
            o=np.outer(fams[(0,j)]['tr'][n0,:],fams[(k,l)]['tr'].ravel()).astype(np.int64)%p
            S=S-(o*inv9)%p
        S=(S%p).reshape(N,N,N)
        order=[j,k,l]; inv=[order.index(m) for m in (1,2,3)]
        return S.transpose(inv)
    for n0 in range(N):
        Ks={}
        for kind in ('Y','Z'):
            a=np.zeros((N,N,N),dtype=np.int64)
            for pr in pairings: a+=chw[pr]*slice_(kind,pr,n0)      # < 3*2^40
            Ks[kind]=((a%p)*w123)%p*int(W[0][n0])%p
        for kind in ('X','Y','Z'):
            a=np.zeros((N,N,N),dtype=np.int64)
            for pr in pairings: a+=slice_(kind,pr,n0)
            a%=p
            for col,K in (('metric','Y'),('form','Z')):
                acc[(kind,col)]=(acc[(kind,col)]+int(np.sum(a*Ks[K])%p))%p
    return (s,t,u),acc,int(np.prod(E2))
def crt(res):
    M=1;x=0
    for p,r in res:
        k=((r-x)*pow(M,-1,p))%p; x=x+M*k; M*=p
    if x>M//2: x-=M
    return x
if __name__=='__main__':
    quartets=[ [(5,3,4),(5,-3,-4),(-5,-5,0),(-5,5,0)],
               [(5,3,4),(5,-3,-4),(-5,-4,-3),(-5,4,3)],
               [(5,3,4),(5,-3,-4),(-5,0,-5),(-5,0,5)],
               [(5,3,4),(5,-3,-4),(-5,3,-4),(-5,-3,4)] ]
    allres=[]
    for q in quartets:
        t0=time.time(); per={}
        for p in PR:
            tp=time.time(); stu,o,scale=run_mod(q,p); print("  prime",p,"done",round(time.time()-tp,1),"s",flush=True)
            for k,v in o.items(): per.setdefault(k,[]).append((p,v))
        vals={}
        for k,lst in per.items():
            x=crt(lst); assert crt(lst[:4])==x, ('CRT not stable',k)
            vals[k]=F(x,scale)
        s,t,u=[int(x) for x in stu]; B=(s*s+t*t+u*u)**3; D=(s*t*u)**2
        allres.append((B,D,vals)); print(stu,{('%s_%s'%k):str(v) for k,v in vals.items()},round(time.time()-t0,1),'s',flush=True)
    out={}
    for key in allres[0][2]:
        (B0,D0,v0),(B1,D1,v1)=[(F(r[0]),F(r[1]),r[2][key]) for r in allres[:2]]
        det=B0*D1-B1*D0; a=(v0*D1-v1*D0)/det; b=(B0*v1-B1*v0)/det
        chk=[a*r[0]+b*r[1]-r[2][key] for r in allres[2:]]
        assert all(c==0 for c in chk), (key,chk)
        out['%s_%s'%key]=[str(a),str(b)]
    print(json.dumps(out,indent=1))
    json.dump({'fit_a_b_in_(B,D)':out,'raw':[[str(r[0]),str(r[1]),{('%s_%s'%k):str(v) for k,v in r[2].items()}] for r in allres],
               'primes':PR},open('out/g12_superspace_exact.json','w'),indent=1)
