"""Pauli cubic paired with the quadratic-gravitino SUSY source on two projected paths."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
import physical_factors as pf
s,r,b,bc,m=pf.s,pf.r,pf.b,pf.bc,pf.m


def singleton(axis):
    return {1<<axis:1}


def exterior(A,B):
    z={}
    for i,x in A.items():
        for j,y in B.items():
            k,c=b.wedge(b.items(i)+b.items(j))
            if c: z[k]=z.get(k,0)+x*y*c
    return r.clean(z)


def ins(axis,form):
    return s.add(*((v,dict(b.interior(axis,b.items(k)))) for k,v in form.items()))


def gamma(form,spin):
    return s.add(*((v*c,dict(r.blade(b.items(k),i))) for k,v in form.items() for i,c in spin.items()))


def beta(A,B):
    ans=0
    for i,c in A.items():
        j=31^i
        if j not in B: continue
        d=i.bit_count()
        orient=b.wedge(b.items(i)+b.items(j))[1]
        ans+=c*B[j]*(-1)**(d*(d+1)//2)*orient
    return ans


def split(z):
    rows={}
    for i,c in z.items():
        v,k=divmod(i,32)
        rows.setdefault(v,{})[k]=c
    v0=next(iter(rows))
    spin=rows[v0]
    i0=next(iter(spin))
    vec={1<<v:q.get(i0,0)/spin[i0] for v,q in rows.items()}
    for v,q in rows.items():
        assert q=={k:vec[1<<v]*a for k,a in spin.items()}
    return vec,spin


def rotate(A,B):
    # g(f_i)=f_i+sum_j B_ji e_j, and g fixes L and n.
    result={}
    for mask,c in A.items():
        z={0:c}
        for i in b.items(mask):
            v=singleton(i)
            if 5<=i<10:
                v.update({1<<j:B[j][i-5] for j in range(5) if B[j][i-5]})
            z=exterior(z,v)
        result=s.add((1,result),(1,z))
    return result


def spin_rotate(u,B):
    spin=dict(u)
    for i,j in combinations(range(5),2):
        c=Q(B[i][j],2)
        if c:
            spin=s.add((1,spin),(c,gamma({(1<<i)|(1<<j):1},spin)))
    return spin


def factor_source(U,W):
    u,sp=U; v,t=W
    P=exterior(u,v)
    L={1<<i:beta(sp,gamma(singleton(r.dual(i)),t)) for i in range(11)}
    L=r.clean(L)
    D={1<<i|1<<j:beta(sp,s.add(*((c,dict(r.blade((r.dual(i),r.dual(j)),z))) for z,c in t.items())))
       for i,j in combinations(range(11),2)}
    D=r.clean(D)
    assert D==exterior(singleton(10),L)
    flux=exterior(P,D)
    return P,L,flux


def permute(form,perm):
    def axis(i):
        return (perm[i%5]+5*(i>=5)) if i<10 else 10
    return s.add(*((c*o,{n:1}) for k,c in form.items() for n,o in [b.wedge(tuple(axis(i) for i in b.items(k)))]))


def pairing_sign(i):
    return beta({i:1},{31^i:1})


def pull_vertex(read,form):
    Y={32*r.dual(j//32)+(31^(j%32)):v*pairing_sign(31^(j%32)) for j,v in read.items()}
    U=s.add(*((a,r.operate(Y,lambda j:r.vertex(b.items(f),j))) for f,a in form.items()))
    return {32*r.dual(j//32)+(31^(j%32)):v*pairing_sign(j%32) for j,v in U.items()}


def test(B,perm=tuple(range(5))):
    F,M=pf.get_factors()
    assert len(F)==len(M)==1
    U,read=F[0]; W,C=M[0]
    u,ss=split(U); v,tt=split(W)
    vr,tr=rotate(permute(v,perm),B),spin_rotate(permute(tt,perm),B)
    P,L,flux=factor_source((u,ss),(vr,tr))
    ps,_=s.waves(pf.order,bc.point,Q(0))
    # Reversing the second chain's momenta flips its first normal and its derivative mark.
    form=exterior(permute({1<<i:a for i,a in enumerate(ps[5]) if a},perm),rotate(permute(C,perm),B))
    # Overall left/right and Fourier signs stripped. The two reversal signs multiply to +1.
    pull=pull_vertex(read,form)
    out=[]
    for xi in range(32):
        spin={xi:1}
        Fc=gamma(flux,spin)
        omega_term=0; flux_term=0
        for j in range(11):
            y=r.dual(j)
            omega=s.add((L.get(1<<j,0),P),(1,exterior(L,ins(y,P))))
            a=gamma(omega,spin)
            h=s.add((1,gamma(singleton(y),Fc)),(-3,gamma(ins(y,flux),spin)))
            omega_term+=sum(k*pull.get(32*j+z,0) for z,k in a.items())
            flux_term+=sum(k*pull.get(32*j+z,0) for z,k in h.items())
        out.append((Q(omega_term,16),Q(flux_term,48)))
    return out


def main():
    matrices=[[[0]*5 for _ in range(5)]]
    B=[[0]*5 for _ in range(5)]
    for a,c,v in ((0,1,1),(0,3,-1),(1,2,2),(2,4,1),(3,4,1)):
        B[a][c]=v; B[c][a]=-v
    matrices.append(B)
    for B in matrices:
        for perm in (tuple(range(5)),(1,2,3,4,0)):
            z=test(B,perm)
            print("spin and supercovariant flux",perm,[(i,a,b,a+b) for i,(a,b) in enumerate(z) if a or b],flush=True)


if __name__=="__main__":
    main()
