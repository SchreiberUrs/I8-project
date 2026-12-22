"""Characteristic-zero rank via exact integral highest vectors and Gram matrices."""
from math import gcd,lcm,isqrt
from fractions import Fraction
import os
os.environ.setdefault('I8_TATE_PRIME','1000003')
from B5_soft_tate_maps import *
from flint import fmpz_mat
def centered(v):return (v+P//2)%P-P//2
@cache
def recon(z):
    if not z:return Fraction(0)
    r,s=P,0;u,v=z,1
    while abs(u)>isqrt(P//2):
        q=r//u;r,u=u,r-q*u;s,v=v,s-q*v
    return Fraction(u,v)
def lift(H):
    out=np.zeros_like(H)
    for j,col in enumerate(H.T):
        xs={int(k):recon(int(k)) for k in np.unique(col)}
        den=lcm(*(v.denominator for v in xs.values()))
        for k,q in xs.items():out[col==k,j]=int(den*q)
    return out
def raw(d,a,op,x,slot=-1):
    b=add(a,roots[op] if slot<0 else W[op]);e=d if slot<0 else dest(d,slot)
    out=np.zeros((len(basis(e,b)[0]),x.shape[1]),np.int64)
    r,c,v=links(d,a,op,slot)
    if len(r):np.add.at(out,r,centered(v)[:,None]*x[c])
    return out
@cache
def HZ(d,a):
    h=lift(highest(d,a))
    assert all(not np.any(raw(d,a,k,h)) for k in range(3)),('lift failed',d,a)
    return h
def orbitZ(d,a,h,n):
    memo={(): (a,h)}
    def rep(word):
        if word not in memo:
            b,y=rep(word[:-1]);op=word[-1];memo[word]=(add(b,roots[op]),raw(d,b,op,y))
        return memo[word]
    co=[[(t,recon(c)) for t,c in row] for row in words(n)]
    den=lcm(*(c.denominator for row in co for t,c in row))
    basic=np.eye(8,dtype=np.int64)
    top=basic[7];ops=sops[3:]
    if n==2:
        top=np.kron(top,top);ops=[np.kron(e,basic)+np.kron(basic,e) for e in ops]
    orb={():top}
    def universal(t):
        if t not in orb:orb[t]=ops[t[-1]-3]@universal(t[:-1])
        return orb[t]
    for j,row in enumerate(co):
        v=sum(int(c*den)*universal(t) for t,c in row)
        if n==1:assert np.array_equal(v,den*basic[j])
        else:assert np.array_equal(8*v,den*(4*(np.kron(basic[7],basic[j])+np.kron(basic[j],basic[7]))-int(B[7,j])*B.ravel()))
    return den,[sum(int(den*c)*rep(t)[1] for t,c in row) for row in co]
def output(deg):
    # In both output branches use values and Laplacians, without projection denominators.
    spans={};width=0
    for d in configs(deg):
        for a in weightlist[deg]:
            n=multiplicity(d,a);spans[d,a]=slice(width,width+n);width+=n
    blocks={}
    for (d,a),sl in spans.items():
        h=HZ(d,a)
        if not h.shape[1]:continue
        den,im=orbitZ(d,a,h,deg) if any(a) else (1,None)
        for i,k in enumerate(K):
            e=dest(d,i)
            if e[i]>2 and k=='small':continue
            vals={}
            if any(a):
                vals[weightlist[deg+1][0]]=den*raw(d,a,7,h,i)
                vals[weightlist[deg+1][1]]=(2*deg)*sum(int(B[j,7^j])*raw(d,add(W[7^j],S) if deg==2 else tuple(W[7^j]),j,im[7^j],i) for j in range(8))
            else:vals[S]=20*raw(d,a,7,h,i)
            for wt,A in vals.items():
                if (e,wt) not in blocks:blocks[e,wt]=np.zeros((A.shape[0],width),np.int64)
                blocks[e,wt][:,sl]=A
    gram=fmpz_mat(width,width)
    for x in blocks.values():
        z=int(np.abs(x).max(initial=0));assert z*z*len(x)<2**63
        gram+=fmpz_mat((x.T@x).tolist())
    return gram
def check_raw():
    from B5_soft_clifford_modules import G,extops,eye as eye0,vops,packed
    for k in set(K):
        for d in range(4 if k!='small' else 3):
            m=mod(k,d);j={'extra':2,'mid':4,'small':2,'zero':0,'large':6}[k]-d
            a,_,_=extops(j)
            if k=='extra':
                az,_,_=extops(j+2)
                a=packed([np.array([np.kron(v,eye0(a.shape[1]))+np.kron(eye0(7),t) for v,t in zip(vops,a)]),az])
            for t,v in zip(a,m.A):assert np.array_equal(t@m.C,m.C@centered(v))
            if d<3 and (k!='small' or d<2):
                n=mod(k,d+1)
                for t,v in zip(m.rawD,diff(k,d)):assert np.array_equal(t@m.C,n.C@centered(v))
def run():
    check_raw()
    ranks=[]
    for deg in (1,2):
        g=output(deg)
        rank=g.rank();ranks.append(rank)
        print('degree',deg,'width',g.ncols(),'Gram Q rank',rank,flush=True)
    print('exact H2',188-sum(ranks))
if __name__=='__main__':run()



