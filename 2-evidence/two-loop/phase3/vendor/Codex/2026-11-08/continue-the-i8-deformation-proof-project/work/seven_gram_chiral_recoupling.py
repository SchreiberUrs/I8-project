"""Six-plane two-form Cartan component in the five-plane angular-four read."""
from functools import cache
from itertools import combinations,product
from pathlib import Path
import json
import numpy as np
from seven_gram_dterm import P,sg,wedge,con
from seven_gram_dterm_pair import inverse


def chiral_basis(kind='alternating'):
    pairs=[]
    for s,t in ((0,0),(0,1),(1,1)):
        q={}
        for h in range(3):
            for u,v,sign in ((h,h+3,1),(h+3,h,-1)):
                i,j=1<<(2*u+s),1<<(2*v+t)
                q[i|j]=q.get(i|j,0)+sign*sg(i,j)
        pairs.append(q)
    basis={}
    start={'alternating':5,'symmetric':3,'scalar':0,'square':15,'hook':23}[kind]
    queue=[{start:1}]
    vectors=[]
    for raw in queue:
        v=np.zeros(4096,dtype=np.int64)
        for i,c in raw.items():v[i]=c%P
        for i,row in sorted(basis.items()):
            if v[i]:v=(v-v[i]*row)%P
        nz=np.flatnonzero(v)
        if not len(nz):continue
        i=nz[0];v=v*pow(int(v[i]),-1,P)%P
        basis[i]=v;vectors.append(v)
        d={int(m):int(v[m]) for m in np.flatnonzero(v)}
        for op in pairs:
            queue.append(wedge(op,d))
            queue.append(con(op,d))
    assert len(vectors)=={'alternating':35,'symmetric':14,'scalar':30,'square':5,'hook':10}[kind]
    V=np.array(vectors)
    # Pair with the label symplectic Weyl flip before taking spinor top.
    dual=np.zeros_like(V)
    for m in range(4096):
        slots=[i for i in range(12) if m>>i&1]
        flipped=[(i+6)%12 for i in slots]
        n=sum(1<<j for j in flipped)
        glyph=(-1)**(sum(i>=6 for i in slots)
                      +sum(i>j for k,i in enumerate(flipped) for j in flipped[k+1:]))
        z=len(slots)
        dual[:,4095^n]=glyph*sg(4095^n,n)*(-1)**((12-z)*(11-z)//2)*V[:,m]
    g=V@dual.T%P
    assert np.array_equal(g,g.T)
    inv=inverse(g)
    # Verify each of the six flavour generators preserves the spin pairing.
    for q in pairs:
        for action in (wedge,con):
            A=[]
            for vec in V:
                d={int(m):int(vec[m]) for m in np.flatnonzero(vec)}
                result=action(q,d)
                a=np.zeros(4096,dtype=np.int64)
                for m,c in result.items():a[m]=c%P
                A.append(a)
            ag=np.array(A)@dual.T%P
            assert not np.any((ag+ag.T)%P)
    return V,inv


@cache
def read_pattern(target):
    vac=sum(1<<(4*h+s) for h in range(6) for s in (1,3))
    ii=next(x for x in range(P) if x*x%P==P-1)
    rt=next(x for x in range(P) if x*x%P==2)
    opts=[]
    for r in range(12):
        h,s=divmod(r,2)
        a,b=4*h+2*s,4*((h+3)%6)+2*s+1
        v=(target>>a&1,target>>b&1)
        opts.append(((0,0),) if v==(0,1) else ((1,1),) if v==(1,0) else ((1,0),(0,1)))
    ls=[];rs=[];values=[]
    for occ in product(*opts):
        L,R=(sum(o[k]<<j for j,o in enumerate(occ)) for k in (0,1))
        assert L.bit_count()+R.bit_count()==12
        m=vac
        c=sg(L,R)
        for r in range(11,-1,-1):
            l,y=occ[r]
            if not (l or y):continue
            h,s=divmod(r,2)
            a,b=1<<(4*h+2*s),1<<(4*((h+3)%6)+2*s+1)
            if not target&b:
                c*=sg(b,m^b)*(1 if h<3 else -1)*(-1 if y else 1)
                m^=b
            if target&a:
                c*=sg(a,m)
                m|=a
            if l and y:c*=2
        assert m==target
        ls.append(L);rs.append(R);values.append(c*pow(ii,R.bit_count(),P)*pow(rt,-12,P)%P)
    return np.array(ls),np.array(rs),np.array(values)


def theta_read(V,inv,target,other=None):
    if other is None:other=V
    ls,rs,coeff=read_pattern(target)
    vals=((V[:,ls].T@inv%P)*other[:,rs].T).sum(axis=1)%P
    return int(coeff@vals%P),int(np.count_nonzero(vals))


def label_maps(W, simple=0):
    assert simple in (0,1)
    swap=np.zeros_like(W)
    mixed=np.zeros_like(W)
    a,b=simple,simple+1
    permutation=list(range(6))
    for j in (0,3):
        permutation[j+a],permutation[j+b]=permutation[j+b],permutation[j+a]
    for m in range(4096):
        slots=[i for i in range(12) if m>>i&1]
        flip=[2*permutation[i//2]+i%2 for i in slots]
        j=sum(1<<i for i in flip)
        sign=(-1)**sum(u>v for k,u in enumerate(flip) for v in flip[k+1:])
        swap[:,j]=sign*W[:,m]%P
        for h,k,sgn in ((a,b,1),(3+b,3+a,-1)):
            for s in (0,1):
                x,y=1<<(2*h+s),1<<(2*k+s)
                if not m&x or m&y:continue
                t=m^x
                mixed[:,t|y]=(mixed[:,t|y]+sgn*sg(x,t)*sg(y,t)*W[:,m]*pow(2,-1,P))%P
    return swap,mixed


def run():
    V,inv=chiral_basis()
    M=sum(1<<(4*h+s) for h in (0,1,2,5) for s in (0,1))
    coeff,terms=theta_read(V,inv,M)
    print('exterior-eight Cartan read',coeff,'terms',terms,flush=True)
    W,H=chiral_basis('symmetric')
    mask4=sum(1<<(4*h+s) for h in (0,1,2,4,5) for s in (0,1))+(1<<2)+(1<<3)
    coeff4,terms4=theta_read(W,H,mask4)
    assert coeff and coeff4
    print('symmetric Cartan angular-four middle read',coeff4,flush=True)
    swap,mixed=label_maps(W)
    def cross(mask):
        return (theta_read(W,H,mask,swap)[0]+theta_read(swap,H,mask,W)[0]
                -2*theta_read(mixed,H,mask)[0])%P
    c8=cross(M)
    for e in combinations(range(6),5):
        for f in combinations(range(6),5):
            for i,j in product(range(6),repeat=2):
                groups=[e,f,(i,),(j,)]
                if tuple(sum(int(h in g)-int(h+3 in g) for g in groups) for h in range(3))!=(2,2,0):
                    continue
                q=sum(1<<(4*h+s) for s,g in enumerate(groups) for h in g)
                v12=theta_read(V,inv,q)[0];c12=cross(q)
                d=(coeff*c12-v12*c8)%P
                if d:break
            else:continue
            break
        else:continue
        break
    assert d
    print('two multiplicity columns',[[coeff,c8],[v12,c12]],'minor',d,flush=True)
    Path(__file__).with_name('seven-gram-chiral-recoupling.json').write_text(
        json.dumps(dict(prime=P,flavour_dimension=len(inv),mask=M,value=coeff,contributions=terms,
        symmetric=dict(flavour_dimension=len(H),mask=mask4,value=coeff4,contributions=terms4),
        label22=dict(eight_mask=M,twelve_mask=q,matrix=[[coeff,c8],[v12,c12]],minor=d))))


if __name__=='__main__':
    run()
