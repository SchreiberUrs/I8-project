"""Strict six-dimensional dual slice about a nonsoft null three-plane.
Check the normal symplectic quotient, the direct ambient-spin symbol and stabilizer Weyl multiplicities.
"""
from B8_plane_reconstruct import Mat,E,J,gamma,axis,join,eye
from B8_nine_plane_d9 import W,sha256,json
from B9_rank4_normal import ker,columns
from functools import cache
from pathlib import Path
from itertools import combinations,permutations,product
from random import Random
def stack(v):return Mat(sum((x.tolist() for x in v),[]))
def direct(n):
    rng=Random(1300+n)
    hh=[[int(i==j) for j in range(3)] for i in range(3)]+[[rng.randint(-5,5) for k in range(3)] for i in range(n-4)]
    hh.append([-sum(a) for a in zip(*hh)])
    assert all(any(x) for x in hh)
    h=[Mat(11,1,x+[0]*8) for x in hh];rank=stack([gamma(p) for p in h]).rank();assert rank==28
    g=join([axis(32,i) for i in (0,8,16,24)])
    assert stack([gamma(x) for x in h])*g==Mat(32*n,4)
    N=[];U=[];omega=Mat(2*n,2*n);S=Mat(3,2*n)
    for i,hi in enumerate(hh):
        j=next(j for j,x in enumerate(hi) if x);ref=Mat(3,1,[int(k==j) for k in range(3)])/hi[j]
        N.append(sum((ref[k,0]*E[k+5] for k in range(3)),0*E[0]))
        v=[axis(3,k)-hi[k]*ref for k in range(3) if k!=j]
        for z,x in enumerate(v):
            for k in range(3):S[k,2*i+z]=x[k,0]
        area=join([ref,*v]).det();assert area
        omega[2*i,2*i+1]=area;omega[2*i+1,2*i]=-area;U.append(v)
    kerS=ker(S);restriction=kerS.transpose()*omega*kerS
    assert restriction.rank()==2*n-6 and restriction.nrows()-restriction.rank()==3
    # k=2 hard generators and their quotient in the full eleven-dimensional spin frame:
    # dQ_g(v) is slash(v)g after multiplying by slash(h); the numerical factor comes from {slash(h),slash(n)}=2.
    hard=stack([gamma(p) for p in h])
    def flatten(M):return stack([Mat(M.nrows(),1,[M[i,j] for i in range(M.nrows())]) for j in range(M.ncols())])
    coords=[]
    for j in range(kerS.ncols()):
        mats=[]
        for i in range(n):
            z=kerS[2*i,j]*U[i][0]+kerS[2*i+1,j]*U[i][1]
            y=sum((z[k,0]*E[5+k] for k in range(3)),0*E[0])
            assert gamma(h[i])*gamma(N[i])*gamma(y)*g==2*gamma(y)*g
            mats.append(gamma(y)*g)
        coords.append(flatten(stack(mats)))
    # Independent constant spin shifts for each lost ghost coefficient; all remain fixed across legs.
    X=Mat(hard.nrows()*4,hard.ncols()*4)
    for a in range(4):
        for i in range(hard.nrows()):
            for j in range(32):
                if hard[i,j]:X[a*hard.nrows()+i,a*32+j]=hard[i,j]
    assert columns(X,join(coords)).rank()-4*rank==2*n-6
    return dict(m=n,hard_rank=rank,lost=4,normal_rank=2*n-6,positive_top=2*n-4,symplectic_t=(2*n-6)//2)
@cache
def kostant(a,b):
    if a<0 or (a+b)%2 or a+b<0:return 0
    s=(a+b)//2
    return sum(1 for i in range(a//2+1) for j in range(a+1) if 2*i+j<=a and i+j<=s)
def weight(a,b,u,v):
    # Positive roots of C2: e1-e2, 2e2, e1+e2, 2e1. rho=(2,1).
    s=0
    for perm in permutations(range(2)):
        xy=[(a+2,b+1)[j] for j in perm]
        for p,q in product((-1,1),repeat=2):
            s+=p*q*(-1)**(perm==(1,0))*kostant(p*xy[0]-u-2,q*xy[1]-v-1)
    return s
def main():
    spin=[direct(i) for i in (7,9,10)]
    char=[]
    for a in range(7):
        for b in range(a+1):
            dim=(a-b+1)*(b+1)*(a+2)*(a+b+3)//6
            assert sum(weight(a,b,i,j) for i in range(-a,a+1) for j in range(-a,a+1))==dim
            w0=weight(a,b,0,0);wr=weight(a,b,1,-1);inv=w0-wr
            assert inv==int(a%2==0 and b%2==0)
            if a==5:char.append([a,b,dim,w0,wr,inv])
    f=W/'B9-rank3-strict.json'
    f.write_text(json.dumps(dict(spin=spin,C2_to_GL2=char,all_checked_C2_types_through_first_row_6=28,
        inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),W/'B8_plane_reconstruct.py',W/'B9_rank4_normal.py')}),separators=(',',':'))+'\n')
    print(spin,char,sha256(f.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':main()
