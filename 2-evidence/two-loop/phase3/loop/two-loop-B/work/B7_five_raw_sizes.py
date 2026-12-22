"""Size of the actual polynomial Ward matrix at a five-soft one-mark slice."""
from B7_five_branch import *
from B7_global_dimensions import isprime,pw
import numpy as np,sys
def irrdim(q):
    rr=(7,5,3,1);u=tuple(x+y for x,y in zip(q,rr))
    return int(prod(F(i,j) for i,j in zip(u,rr))*prod(F(u[i]**2-u[j]**2,rr[i]**2-rr[j]**2) for i,j in combinations(range(4),2)))
def comp(w,chi,p=None):
    M=22
    if p:
        rem=lambda x:x%p
        div=lambda x,k:x*pow(k,-1,p)%p
    else:
        rem=lambda x:x
        div=lambda x,k:x//k
    def harmonic(k,a):return sum(chi((2*h,0,0,0),a) for h in range(k,-1,-2))
    Bs=((2,2,2,0),(4,0,0,0));Fs=((3,1,1,1),)
    @cache
    def single(w,n,a):
        t=w+n;ans=0;rr=(9,7,5,3,1)
        for sc in Fs if t%2 else Bs:
            if t<sc[0]:continue
            v=tuple(x+y for x,y in zip((t,*sc),rr))
            for j in range(5):
                for sg in (1,-1):
                    d=(v[0]-sg*v[j])//2
                    if d>w:continue
                    lam=tuple(x-y for x,y in zip(v[:j]+v[j+1:],rr[1:]))
                    ans+=sg*(-1)**j*rem(harmonic(w-d,a)*chi(lam,a))
        return rem(ans)
    H=[[1]+[0]*M]
    for s in range(1,5):
        v=[0]*(M+1)
        for j in range(1,s+1):
            for n in range(2,M//j+1):
                ch=single(0,n,j)*(-1 if j%2==0 and n%2 else 1)
                for k in range(M+1-j*n):
                    v[k+j*n]=rem(v[k+j*n]+rem(ch*H[s-j][k]))
        H.append([div(z,s) for z in v])
    def body(m):return rem(sum(rem(H[4][m-n]*single(w,n,1)) for n in range(m+1)))
    S=chi((1,1,1,1),1);G=(1,S,div(rem(rem(S*S)+chi((1,1,1,1),2)),2))
    return [rem(gh*(body(20+h)-body(18+h))) for h,gh in enumerate(G)]
def sizes(w,L,p):
    nodes=np.array(list(combinations(range(1,(L+1)//2),4)));N=len(nodes);rr=(7,5,3,1)
    root=next(u for j in range(2,p) if (u:=pow(j,(p-1)//L,p))!=1);tab=np.array([pow(root,j,p) for j in range(L)],np.int64)
    @cache
    def sine(j,n):return (tab[(nodes[:,j]*n)%L]-tab[(-nodes[:,j]*n)%L])%p
    @cache
    def det(v,a):
        out=np.zeros(N,np.int64)
        for s,sg in perm4:
            b=1
            for j in range(4):b=b*sine(j,a*v[s[j]])%p
            out+=sg*b
        return out%p
    @cache
    def recip(a):
        d=det(rr,a);assert np.all(d)
        return pw(d,p-2,p)
    @cache
    def chi(q,a):return det(tuple(x+y for x,y in zip(q,rr)),a)*recip(a)%p
    # B4 has sixteen positive roots, hence positive delta-square sign.
    d=det(rr,1);wt=(d*d%p)*pow(pow(L,4,p),-1,p)%p
    assert int(wt.sum()%p)==1
    return [int((wt*z%p).sum()%p) for z in comp(w,chi,p)]
def main(w):
    bound=comp(w,lambda q,a:irrdim(q));assert min(bound)>0
    # Max doubled coordinate in each small constituent is <=2w+4 or 4;
    # add 2 for ghosts and 14 for the Weyl density. All scalar exponents even.
    L=43
    while 2*L<=2*w+4+16+2+14 or not isprime(L):L+=2
    mod=1;v=[0]*3;res=[];p=L*(1000000//L)+1
    while mod<=max(bound):
        while not isprime(p):p+=L
        z=sizes(w,L,p)
        v=[a+mod*((t-a)*pow(mod,-1,p)%p) for a,t in zip(v,z)];mod*=p
        res.append((p,z));p+=L
    assert all(0<=a<=b for a,b in zip(v,bound))
    q=R/f'B7-five-raw-sizes-{w}.json';q.write_text(json.dumps(dict(w=w,dimensions=v,ambient_bound=bound,residues=res,period=L,inputs={Path(__file__).name:sha256(Path(__file__).read_bytes()).hexdigest()}),separators=(',',':'))+'\n')
    print('five raw cochain sizes',w,v,bound,sha256(q.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':main(int(sys.argv[1]))
