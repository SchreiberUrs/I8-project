"""Independent soft, reference-vector, representation and worldline controls."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations,combinations_with_replacement,permutations,product
from math import comb,factorial,prod
from six_check import LAM,TIL,SIGN,cubics,det,mass,matrix,matchings,padded,simplex_cube
import normal_forms as nf

def plethysm(n):
    # Direct monomial enumeration of Sym^n(wedge^q C^6), followed by alternation.
    result={}
    perms=[(p,(-1)**sum(a>b for a,b in combinations(p,2))) for p in permutations(range(6))]
    def enc(v):return sum(a<<(4*i) for i,a in enumerate(v))
    for q in range(1,6):
        mon=[sum(1<<(4*i) for i in sub) for sub in combinations(range(6),q)]
        char=Counter(sum(v) for v in combinations_with_replacement(mon,n))
        for rev in combinations_with_replacement(range(7),n-4):
            rho=rev[::-1]
            if 12+sum(rho)!=n*q:continue
            tau=(6,6)+rho+(0,0)
            high=tuple(sum(k>i for k in tau) for i in range(6))
            mult=0
            for p,sg in perms:
                w=tuple(high[i]+p[i]-i for i in range(6))
                if min(w)>=0 and max(w)<=n:mult+=sg*char[enc(w)]
            if mult:
                lam=tuple(4-q+i for i in rho)
                flav=tuple(sum(x>j for x in lam) for j in range(8))
                dyn=''.join(str(a-b) for a,b in zip(flav,flav[1:]))
                result[dyn]=result.get(dyn,0)+mult
    return result

def polynomial_product(a,b):
    res=Counter()
    for (i,j),x in a.items():
        for (k,l),y in b.items():res[i+k,j+l]+=x*y
    return dict(res)
def cube_integrals():
    # Unordered circle positions 0, x, y. Integrate over 0<y<x<1 and double.
    u={(0,0):Q(-1,6),(1,0):1,(2,0):-1}
    uy={(j,i):v for (i,j),v in u.items()}
    ud={(0,0):Q(-1,6),(1,0):1,(0,1):-1,(2,0):-1,(0,2):-1,(1,1):2}
    tri=polynomial_product(polynomial_product(u,uy),ud)
    three=polynomial_product(polynomial_product(u,u),u)
    parallel=sum(Q(v,i+1) for (i,j),v in three.items())
    triangle=2*sum(Q(v,(j+1)*(i+j+2)) for (i,j),v in tri.items())
    return parallel,triangle

def worldline(s):
    m,b=cube_integrals()
    tri=sum(s[i][j]*s[j][k]*s[k][i] for i,j,k in combinations(range(6),3))
    par=sum(s[i][j]**3 for i,j in combinations(range(6),2))
    return -(m*par+6*b*tri)/16

def tensors(l,t,refs):
    # Lorentz components in the order 00,01,10,11 of a momentum bispinor.
    def lower(v):return [Q(v[3],2),Q(-v[2],2),Q(-v[1],2),Q(v[0],2)]
    def outer(x,y):return [i*j for i in x for j in y]
    out=[]
    for i,ref in enumerate(refs):
        p=outer(l[i],t[i])
        if i<2:
            e=[Q(v,det(t[i],t[ref])) for v in outer(l[i],t[ref])]
        else:
            e=[Q(v,det(l[ref],l[i])) for v in outer(l[ref],t[i])]
        pl,el=lower(p),lower(e)
        assert sum(a*b for a,b in zip(p,el))==0
        out.append([[p[a]*el[b]-e[a]*pl[b] for b in range(4)] for a in range(4)])
    return out

def t8(fs):
    def trace(word):
        m=fs[word[0]]
        for k in word[1:]:
            m=[[sum(m[i][a]*fs[k][a][j] for a in range(4)) for j in range(4)] for i in range(4)]
        return sum(m[i][i] for i in range(4))
    return 8*sum(trace(w) for w in ((0,1,2,3),(0,2,1,3),(0,1,3,2)))-2*sum(
        trace((0,i))*trace(tuple(j for j in range(1,4) if j!=i)) for i in range(1,4))

def gauge_check():
    a=tensors(LAM,TIL,(4,4,4,4))
    b=tensors(LAM,TIL,(5,5,5,5))
    assert a==b
    base=t8(a)
    assert base
    t=(Q(2),Q(-3),Q(5),Q(7,2),Q(-11,3),Q(13))
    l=tuple(tuple(r*i for i in p) for r,p in zip(t,LAM))
    til=tuple(tuple(i/r for i in p) for r,p in zip(t,TIL))
    sp=matrix(l,til)
    assert sp==matrix(LAM,TIL)
    alt=t8(tensors(l,til,(1,2,0,4)))
    wt=(t[0]*t[1]/(t[2]*t[3]))**4
    assert alt**2*worldline(sp)==wt*base**2*simplex_cube(matrix(LAM,TIL))
    return base/Q(9**2*15**2),wt

def soft_check():
    # On-shell, momentum-conserving recoil through each single-soft face.
    original=matrix(LAM,TIL)
    for soft in range(6):
        a,b=[i for i in range(6) if i!=soft][:2]
        # Express lambda_soft in the basis on recoil legs; absorb its old p there.
        ca=Q(det(LAM[soft],LAM[b]),det(LAM[a],LAM[b]))
        cb=Q(det(LAM[a],LAM[soft]),det(LAM[a],LAM[b]))
        r=list(TIL)
        for i,c in [(a,ca),(b,cb)]:
            r[i]=tuple(y+c*z for y,z in zip(r[i],TIL[soft]))
        r[soft]=(0,0)
        s=matrix(LAM,r)
        o1,o2,h=cubics(s)
        five=Q(sum(s[i][j]**3 for i,j in combinations(range(6),2)),2)
        assert o2==h==0 and o1==five
        assert simplex_cube(s)==five/6048
    assert original==matrix(LAM,TIL)

def clifford_check():
    # All seven normals. Independent real gamma matrices from the Cayley form.
    seven=[]
    for i in range(1,8):
        ab=1|(1<<i)
        x={ab:1}
        for m,c in nf.C.items():
            if m&ab==ab:x[m^ab]=c*nf.sign(ab,m^ab)
        seven.append(nf.skew(x))
    def apply(arr,v):
        ans=[0]*8
        for i,j,k in arr:ans[j]+=k*v[i]
        return ans
    for i,a in enumerate(seven):
        for j,b in enumerate(seven):
            for n in range(8):
                v=[int(k==n) for k in range(8)]
                u=apply(a,apply(b,v))
                w=apply(b,apply(a,v))
                assert [x+y for x,y in zip(u,w)]==[-2*int(i==j)*x for x in v]
    for v in nf.invariant_basis('11D'):
        for arr in seven:
            gen=[(i,j+8,k) for i,j,k in arr]+[(i+8,j,k) for i,j,k in arr]
            assert not nf.linear_action(v,gen)

if __name__=='__main__':
    print('five and six point local flavours',plethysm(5),plethysm(6))
    print('circle moments',cube_integrals())
    print('t8 and little-group test',gauge_check())
    soft_check()
    clifford_check()

