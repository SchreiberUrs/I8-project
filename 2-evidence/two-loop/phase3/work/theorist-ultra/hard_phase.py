"""Exact one-dimensional phase integration of physical hard-centre normal entries."""
from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import permutations
from math import comb,factorial
import lightcone_cubic as lc
import hard_field_transfer as ff
sf,pf,s,B,ct,r=lc.sf,lc.pf,lc.s,lc.B,lc.ct,lc.r
hc=pf.hc
D=(1,6,9,3,7)


@lru_cache(maxsize=None)
def slot(x,y,b):
    # l_i,r_i are exterior generators in that order. Input b forces the right wedge to b^c.
    common=x&y; single=x^y
    if common&b or (255^(x|y))&(~b): return None
    out=common|(b&single)
    word=0; sg=1
    for mask,first in ((x,True),(y,False)):
        for i in sf.bits(mask):
            left=(first if i&common else bool(i&b))
            z=i if left else i<<8
            sg*=sf.sign(word,z)
            word|=z
            if not left and not i&common: sg=-sg
    assert word==(out|((255^b)<<8))
    sg*=sf.sign(255^b,b)
    ex=y&~x
    return out,sg,(ex&~b).bit_count(),(ex&b).bit_count(),common.bit_count()


def cubic_term(x,y,b,kL,kR):
    term=slot(x,y,b)
    if term is None: return {}
    a,sg,l,rp,c=term; kC=kR-kL
    return {a:sg*kL**l*kR**rp*kC**c}


def blocks(h,dirs):
    waves=[]
    for i in range(8):
        u=pf.upper(h[i]); v=ct.exterior(u,pf.upper(dirs[i]))
        waves.append((u,v))
    return waves


def neutral(z,indices,waves):
    for i in reversed(indices):
        u,v=waves[i]
        z=sf.act(sf.act(z,v,Q(1)),u,Q(1))
        if not z: break
    return z


def projection(z):
    # Outputs f_i tensor e4^e_j. A constant upper-vector, degree-three left source reads each.
    return {32*(5+i)+16+(1<<j):a for i in range(4) for j in range(4)
            if (a:=z.get(32*(5+i)+16+(1<<j),0))}


def beta_integral(terms):
    terms=r.clean(terms)
    if not terms: return Q(0)
    p=min(i for i,j in terms); q=min(j for i,j in terms)
    coeff=defaultdict(Q)
    for (i,j),c in terms.items():
        for k in range(j-q+1): coeff[i-p+k]+=(-1)**k*comb(j-q,k)*c
    coeff=r.clean(coeff)
    if not coeff: return Q(0)
    low=min(coeff); p+=low
    poly=[coeff.get(i,0) for i in range(low,max(coeff)+1)]
    while q<0 and sum(poly)==0:
        total=0; div=[]
        for c in poly[:-1]: total+=c; div.append(total)
        poly=div; q+=1
    assert p>=0 and q>=0,(p,q,poly)
    return sum(Q(c*factorial(p+i)*factorial(q),factorial(p+i+q+1)) for i,c in enumerate(poly))


def mean(h,ids,pre):
    n=len(ids)
    return tuple(sum(Q((t+1 if pre else n-t)*h[j][i],n+1) for t,j in enumerate(ids)) for i in range(4))


def cross(w):
    return {B.sym(i,10):v for i,v in enumerate(w) if v}


def physical(h,slots,dirs,o,src):
    at=next(j for j,i in enumerate(o) if i>=8)
    i=o[at]; left=o[:at]; right=o[at+1:]; u,v=len(left),len(right)
    odd,X=slots[i]; kC=Q(h[i][4]); P=h[i]+(0,)*6
    X=sf.coordinates(pf.screen(pf.move(X,P,-1,odd),odd),odd,1)
    V=blocks(h,dirs)
    Z=neutral(sf.coordinates({src:Q(1)},False,1),right,V)
    covars={}
    before=sf.coordinates(cross(mean(h,left,True)),False,1)
    after=sf.coordinates(cross(mean(h,right,False)),False,1)
    for dl,dr,E,sgn in ((0,1,before,1),(1,0,after,-1)):
        for x,cx in X.items():
            for y,cy in E.items():
                n=y.bit_count()//2
                for b,cb in Z.items():
                    term=slot(x,y,b)
                    if term is None: continue
                    a,sign,nl,nr,shared=term
                    l=u-2-n+nl+(a.bit_count()+1)//2
                    rpow=v+2-n+nr-(b.bit_count()+1)//2
                    weight=(-Q(8**4,1024*factorial(u)*factorial(v))*
                            kC**(4+shared-n+l+rpow)*(-kC)**(-((x.bit_count()+1)//2))*
                            (-1 if l%2 else 1)*sgn*sign)
                    if a not in covars:
                        aa=neutral({a:Q(1)},left,V)
                        covars[a]=projection(sf.to_state(aa,1)) if odd else sf.to_state(aa,1)
                    for m,cc in covars[a].items():
                        yield m,(v+l+dl,u+rpow+dr),weight*cx*cy*cb*cc


def integrate(h,slots,dirs,o,src):
    out=defaultdict(lambda:defaultdict(Q))
    for m,p,c in physical(h,slots,dirs,o,src): out[m][p]+=c
    return r.clean({m:beta_integral(z) for m,z in out.items()})


if __name__=="__main__":
    h,st,_=hc.row(0,0,0); dirs=hc.fixtures()[0][1][2]
    for x,y in ((0,226),(253,226),(84,57),(143,136)):
        for b in range(256):
            full=sf.wedge(lc.sub({x:1},1,-1),lc.sub({y:1},5,-2))
            assert lc.sigma(full,{b:1})==cubic_term(x,y,b,2,5)
    print("exterior substitution checked",flush=True)
    Z={}; cnt=0
    for o in permutations(D):
        Y=integrate(h,st,dirs,o,14); cnt+=bool(Y)
        Z=s.add((1,Z),(1,Y))
    print("labelled physical mixed normal",cnt,sorted(Z.items()),flush=True)
    assert Z[177]==Q(4,105) and Z[210]==Q(2,105) and Z[244]==Q(1,30) and Z[280]==-Q(1,14)

