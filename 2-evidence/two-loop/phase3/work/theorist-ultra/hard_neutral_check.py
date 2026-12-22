"""Hard-centre neutral transfer and null Faddeev-Popov chains in the A12 lift."""
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations, permutations
import passive_flux as pf

hc,ct,s,r,B=pf.hc,pf.ct,pf.s,pf.r,pf.B
PIN="6ce1db308164ad79ac016f10036dc72d69a69fecea6d799c532921f173a1f635"


def column_matrix(F,dim):
    return tuple(ct.gamma(F,{m:1}) for m in range(dim))


def apply(A,z):
    return s.add(*((a,A[j]) for j,a in z.items()))


def verify_neutrals(h,dirs):
    Fs=[]
    for x,d in zip(h[:8],dirs):
        a=tuple(d)+(0,)
        C=hc.form(x,a)
        F=s.derivative(x+(0,)*6,C,1)
        # gamma(F) = gamma(Phi) gamma(f4) with f4 ordered last.
        assert all(m&(1<<9) for m in F)
        phi={m^(1<<9):c for m,c in F.items()}
        P=column_matrix(phi,16)
        assert P[15]=={} and not any(0 in z for z in P)
        assert all(all(j.bit_count()+1==i.bit_count() for j in z) for i,z in enumerate(P))
        U=pf.spinor(x)
        V=ct.exterior(U,pf.spinor(a))
        piv=next(iter(U)); piv2=next(iter(V))
        for z in P:
            if z:
                u,v=z.get(piv,0)/Q(U[piv]),z.get(piv2,0)/Q(V[piv2])
                assert s.add((u,U),(v,V))==z
        Fs.append(P)
    pairs=Counter()
    for i,j in permutations(range(8),2):
        X=[apply(Fs[i],z) for z in Fs[j]]
        pairs[bool(any(X))]+=1
        for k in range(8):
            if k!=i and k!=j:
                assert all(not apply(Fs[k],z) for z in X)
    return pairs


def raw_three(h,slots,orders):
    # All 32 spin columns, with internal slashes containing transverse, normal and dual parts.
    mom=[(2,-1,0,1,5,4,-1,0,2,3,1),(-1,2,3,0,-3,2,4,1,-1,0,2)]
    ps=[pf.upper(z) for z in mom]
    F=[s.derivative(x+(0,)*6,z,1) for x,(_,z) in zip(h[:8],slots[:8])]
    for order in orders:
        for i in range(32):
            Y=ct.gamma(F[order[2]],{i:1})
            for P,j in zip(ps,reversed(order[:2])): Y=ct.gamma(F[j],ct.gamma(P,Y))
            assert not Y


def charged_raw():
    for ori in (0,1):
        for axis in range(4):
            h,slots,_=hc.row(0,ori,axis)
            j=8+ori
            F=s.derivative(h[j]+(0,)*6,slots[j][1],1)
            a=(2,1,-3,4,-1)
            left=pf.upper(a); right=pf.upper(tuple(x+y for x,y in zip(a,h[j])))
            normal={1<<10:1}
            for i in range(32):
                src={i:1}
                z0=ct.gamma(left,ct.gamma(F,ct.gamma(right,src)))
                z1=s.add((1,ct.gamma(normal,ct.gamma(F,ct.gamma(right,src)))),
                         (1,ct.gamma(left,ct.gamma(F,ct.gamma(normal,src)))))
                assert not z0 and not z1
                assert ct.gamma(normal,ct.gamma(F,ct.gamma(normal,src)))==ct.gamma(F,src)


def passive_checks():
    h,slots,_=hc.row(0,0,0)
    dirs=hc.fixtures()[0][1][2]
    # Non-coordinate h on an exact cut with p^+=3 and a nonzero normal component.
    for label in (4,6,7):
        x=h[label]; a=tuple(dirs[label])+(0,)
        e=next(i for i in range(4) if x[i])
        w=[Q(3),Q(2),Q(-1),Q(1)]
        w[e]-=sum(u*v for u,v in zip(w,x))/x[e]
        t=(1,-2,2,3)
        k=Q(3); n=Q(-2)
        R=t+(k,)+tuple(w)+(-(2*sum(u*v for u,v in zip(t,w))+n*n)/(2*k),n)
        num=Counter()
        for odd,z in pf.basis():
            x1=pf.expected(z,odd,x,a,k)
            y=pf.direct(z,odd,x,a,R)
            assert y==s.add((8,x1)),(label,odd,z)
            num[odd]+=bool(y)
        print("hard-centre passive label and nonzero spanning columns",label,dict(num),flush=True)


if __name__=="__main__":
    assert sha256((pf.HERE/"passive_flux.py").read_bytes()).hexdigest()==PIN
    for path,hsh in hc.PINS.items(): assert sha256(path.read_bytes()).hexdigest()==hsh
    h,slots,_=hc.row(0,0,0)
    rows=hc.fixtures()
    print("first fixture nonzero and zero ordered transverse ghost pairs",verify_neutrals(h,rows[0][1][2]),flush=True)
    raw_three(h,slots,permutations((0,4,6,7),3))
    charged_raw()
    print("charged propagator sandwich and 24 full neutral triples verified",flush=True)
    passive_checks()

