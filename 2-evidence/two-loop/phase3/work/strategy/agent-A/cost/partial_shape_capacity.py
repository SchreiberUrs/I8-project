"""Bound what an incomplete three-plane Cauchy certificate can still miss.

A classical first contact at a fixed three-plane in the common eight-plane is
invariant under Spin(5) on the unused tangent coordinates. The eight exterior
flavours restrict as two copies of its four-dimensional spin representation.
Horizontal sign-crossed multiplicities are those of Memo 76, per O(5) label.
"""
from functools import cache
from fractions import Fraction
from itertools import product
from math import prod
from time import perf_counter,process_time
import json
from all_ward_menus import COST,ULTRA,read,shapes,dimension,check_stop
import numpy as np

def transpose(s):return tuple(sum(x>i for x in s) for i in range(8))
def dimension_n(s):
    return int(prod(Fraction(s[i]-s[j]+j-i,j-i) for i in range(len(s)) for j in range(i+1,len(s))))
def grid(p,N=64):
    root=next(pow(i,(p-1)//N,p) for i in range(2,p) if pow(i,(p-1)//2,p)!=1)
    assert pow(root,N,p)==1 and pow(root,N//2,p)==p-1
    z=np.array([pow(root,i,p) for i in range(N)],np.int64)
    ex=np.repeat(np.arange(N),N);ey=np.tile(np.arange(N),N)
    power=lambda a,b:z[(a*ex+b*ey)%N]
    e=[np.ones(N*N,np.int64)]+[np.zeros(N*N,np.int64) for _ in range(8)]
    for a,b in list(product((1,-1),repeat=2))*2:
        c=power(a,b)
        for k in range(8,0,-1):e[k]=(e[k]+c*e[k-1])%p
    den=np.ones(N*N,np.int64)
    for a,b in [(2,0),(0,2),(2,2),(2,-2)]:den=den*(1-power(-a,-b))%p
    assert int(den.sum())%p==N*N%p
    return e,den

def singlet(sh,p,e,den):
    # Dual Jacobi-Trudi for the flavor diagram transpose(sh).
    n=len(sh);D={0:np.ones(len(den),np.int64)}
    for i in range(n):
        out={}
        for mask,x in D.items():
            for j in range(n):
                k=sh[i]-i+j
                if mask>>j&1 or not 0<=k<=8:continue
                m=mask|(1<<j)
                a=(-1)**((mask>>(j+1)).bit_count())*(x*e[k]%p)
                out[m]=(out.get(m,0)+a)%p
        D=out
    f=D[(1<<n)-1];d=dimension_n(transpose(sh));assert f[0]==d%p
    return (int((f*den%p).sum())*pow(len(f),-1,p))%p,int(f.sum())*pow(len(f),-1,p)%p,d

def orthogonal_labels(labels,tests,p):
    from cyclic_nine_grades import nmod_mat
    from A0022_orthogonal import schur,hroots
    import random
    rng=random.Random(9349);beta=[tuple(b) for b in labels['beta']];M=[];Y=[]
    for j in range(len(beta)*2+13):
        x,y=rng.randrange(1,p),rng.randrange(1,p);eig=[1,x,pow(x,-1,p),y,pow(y,-1,p)]
        h=hroots(eig,16,p)
        M.append([schur(b,h,True,p) for b in beta])
        Y.append([schur(tuple(i for i in s if i),h,False,p) for s in tests])
    A=nmod_mat(M,p);B=nmod_mat(Y,p);rr,r=A.transpose().rref();assert r==len(beta)
    piv=[next(j for j in range(rr.ncols()) if rr[i,j]) for i in range(r)]
    sol=nmod_mat([M[i] for i in piv],p).solve(nmod_mat([Y[i] for i in piv],p))
    assert A*sol==B
    return {s:[int(sol[i,j]) for i in range(r)] for j,s in enumerate(tests)}

def main():
    st=perf_counter();cpu=process_time();wts=(2,4,6,8,10)
    labels=read(ULTRA/'rank-three-branch-atlas.json')['rows'][-1]
    L=labels['label'];ds=labels['dimensions'];assert labels['n']==9
    label={tuple(row):mult for row,mult in labels['schur']}
    tests=[s for w in wts for s in shapes(w)]
    allb=orthogonal_labels(labels,tests,65521)
    assert allb==orthogonal_labels(labels,tests,1009)
    xs=[{},{}]
    primes=(998244353,1004535809)
    for ix,p in enumerate(primes):
        e,den=grid(p)
        assert [singlet(s,p,e,den)[0] for s in [(0,),(1,),(2,),(1,1)]]==[1,0,3,1]
        for s in tests:
            check_stop();assert 2*(sum(s)+6)<64
            xs[ix][s]=singlet(s,p,e,den)
    rows=[]
    for s in tests:
        q=tuple(x for x in s if x)
        # Four-plane tables may retain the complementary determinant twist.
        comp=tuple(x for x in (8-y for y in reversed(s)) if x)
        b=allb[s]
        for v in (q,comp):
            if v in label:assert label[v]==b
        assert sum(a*d for a,d in zip(b,ds))==dimension(s)
        horizontal=sum(a*l for a,l in zip(b,L));it=[]
        for j in range(2):
            a=xs[0][s][j];v=xs[1][s][j];p,r=primes
            it.append(a+p*((v-a)*pow(p,-1,r)%r))
        mult,weight0=it;dim=xs[0][s][2]
        assert dim<prod(primes) and dim==xs[1][s][2] and 0<=mult<=weight0<=dim
        rows.append(dict(shape=s,weight=(20-sum(s))//2,dimension=dimension(s),flavor_dimension=dim,
                         neutral_weight=weight0,spin5_singlets=mult,crossed_labels=horizontal,
                         missed_dimension=horizontal*mult,labels=[[labels['beta'][j],x,L[j]] for j,x in enumerate(b) if x]))
    print('shape',next(a for a in rows if a['shape']==(4,3,3,3,3)),flush=True)
    for w in wts:
        print(w,'uncut weight projection',sum(a['missed_dimension'] for a in rows if a['weight']==w),flush=True)
    check_stop();(COST/'partial-shape-capacity.json').write_text(json.dumps(dict(rows=rows,primes=primes,
         grid=64,cpu_s=process_time()-cpu,elapsed_s=perf_counter()-st),separators=(',',':'))+'\n','ascii')
if __name__=='__main__':main()
