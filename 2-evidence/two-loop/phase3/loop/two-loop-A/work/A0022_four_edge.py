"""Exact two-loop transverse spin-two residue for every four-edge routing with tangent external shifts."""
from fractions import Fraction as Q
from functools import cache
from itertools import product
from math import factorial as fac,comb,prod,lcm
from hashlib import sha256
from time import perf_counter
import json
from A0004_tensor import radial
from A0004_vacuum import half_gamma
from A0013_angular_transfer import controls,odd,rising2
from A0022_rank_three_waves import point
from A0021_fixture import mom,dot
def schwinger(i,j,k,edge):
    # U=(a+b)(c+d)+cd; F=ab(c+d)x+acdy+bcdz. Numerator is -cofactor/U in 2*d/dnu of 3kk_z-k_U.k_U.
    cofs=(((2,1),(3,1)),((3,-1),),((0,1),(1,1),(3,1)))
    coeff=Q()
    for t in range(i+1):
        for h,sg in cofs[edge]:
            a=[i+j,i+k,j+k+t,j+k+i-t];a[h]+=1
            A,B,C=a[0]+a[1]+2,a[2]+1,a[3]+1
            assert A+B+C==29
            beta=Q(fac(a[0])*fac(a[1]),fac(A-1))
            coeff-=sg*comb(i,t)*beta*fac(A-1)*fac(B-1)*fac(C-1)*radial(29,A,B,C)
    return coeff/(fac(i)*fac(j)*fac(k))
def choose(a,j):return prod(a-i for i in range(j))/fac(j) if j else Q(1)
@cache
def taylor(exp,normal):
    # Independently do the l bubble first, then expand the effective one-loop integrand at large k on S^10.
    out={}
    for r in range(17):
        for s in range(17-r):
            if (r+s)%2:continue
            for h in range((16-r-s)//2+1):
                g=(16-r-s)//2-h
                idx1=r+h;idx2=s+g
                pref=choose(Q(-1),idx1)*choose(exp,idx2)*comb(idx1,r)*comb(idx2,s)*2**(r+s)
                for t in range(min(r,s)+1):
                    if (r-t)%2:continue
                    # Contract each pair of tangent spherical factors, with an optional orthogonal coordinate squared.
                    ii=h+(r-t)//2;jj=g+(s-t)//2
                    pair=comb(r,t)*comb(s,t)*fac(t)*odd(r-t-1)*odd(s-t-1)
                    u=pref*Q(pair,rising2(11,(r+s)//2+normal))
                    out[ii,jj,t]=out.get((ii,jj,t),Q())+u
    # P.K=(x+y-z)/2, convert the second result into the same invariant monomial basis.
    final={}
    for (i,j,t),c in out.items():
        for a in range(t+1):
            for b in range(t-a+1):
                z=t-a-b;v=comb(t,a)*comb(t-a,b)*(-1)**z
                key=i+a,j+b,z;final[key]=final.get(key,Q())+c*Q(v,2**t)
    return final
def coefficients():
    out={};bubble=half_gamma(-4)*half_gamma(4)**2/fac(8);factor=bubble/(2*half_gamma(5))
    N=taylor(Q(7,2),1);S=taylor(Q(9,2),0)
    for i in range(9):
        for j in range(9-i):
            k=8-i-j;key=i,j,k;sc=[schwinger(i,j,k,h) for h in range(3)]
            kk=-2*factor*N[key];kl=-kk/2;ll=Q(11,40)*kk+Q(1,20)*factor*S[key]
            assert sc==[kk,kl,ll],(key,sc,[kk,kl,ll])
            assert sc==[schwinger(i,k,j,h) for h in [0,1,2]],key
            out[key]=sc
    return out
def kernel(Qs):
    D=lcm(*(v.denominator for row in Qs.values() for v in row));C=[(k,[int(v*D) for v in row]) for k,row in Qs.items()]
    @cache
    def value(x,y,z):
        xx=[x**j for j in range(9)];yy=[y**j for j in range(9)];zz=[z**j for j in range(9)];v=[0]*3
        for (a,b,c),co in C:
            u=xx[a]*yy[b]*zz[c]
            for j,n in enumerate(co):v[j]+=u*n
        return tuple(v)
    return D,value
def table(ps,C):
    D,V=kernel(C);n=len(ps);full=(1<<n)-1
    P=[0*ps[0]]
    for m in range(1,full+1):
        i=m&-m;P.append(P[m^i]+ps[i.bit_length()-1])
    M=[dot(p,p) for p in P]
    # P is the insertion inflow. K and P-K are sums on the two cubic ends (up to sign).
    digest=sha256();examples=[];zero=0;t=perf_counter()
    for m in range(full+1):
        B=full^m;s=B
        while True:
            x,y,z=M[m],M[s],M[B^s];v=V(x,y,z)
            digest.update((','.join(map(str,v))+';').encode())
            if not any(v):zero+=1
            elif len(examples)<4 and x*y*z:examples.append([[m,s,B^s],[x,y,z],[str(Q(k,D)) for k in v]])
            if not s:break
            s=(s-1)&B
    return dict(ordered_assignments=3**n,unique_mass_triples=V.cache_info().currsize,all_three_zero=zero,
        integer_table_sha256=digest.hexdigest(),common_denominator=str(D),examples=examples,seconds=perf_counter()-t)
def main():
    controls();st=perf_counter();Q0=coefficients();q=perf_counter()-st
    rows={3:table(point(9,128)[0],Q0),4:table(mom()[1],Q0)}
    print(json.dumps(dict(quantities=['kk','kl','ll'],coefficients={','.join(map(str,k)):list(map(str,v)) for k,v in Q0.items()},
        normalization='(pi/epsilon) times the printed rational for 2 partial_nu at nu=2 of 3(k_i.z)(k_j.z)-k_i,U.k_j,U. Euclidean propagators 1/(k^2 (k+P)^2 l^2 (l+k+K)^2); x=P^2, y=K^2, z=(K-P)^2.',
        independent_symbolic_equalities=3*len(Q0),bubble_reflection_equalities=len(Q0),kinematic_tables=rows,symbolic_seconds=q,seconds=perf_counter()-st),indent=2))
if __name__=='__main__':main()
