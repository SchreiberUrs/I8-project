"""Independent physical normalization of the connecting symbol. Compute the
Einstein cubic from the second Ricci variation on a four-dimensional Witt
subspace. Verify the hard scalar creator unit in the actual 11D spin matrices.
"""
from A0008_spin_slice import *
from fractions import Fraction as F
from itertools import product
def area(p,q):return p[0]*q[1]-p[1]*q[0]
def cov(v):return np.array([v[2],v[3],v[0],v[1]],dtype=object)
def conn(p,v):
    p=np.asarray(p,dtype=object);v=np.asarray(v,dtype=object);pd,vd=cov(p),cov(v)
    return np.array([[(pd[i]*vd[j]*v+pd[j]*vd[i]*v-vd[i]*vd[j]*p)*F(1,2)
                       for j in range(4)] for i in range(4)],dtype=object)
def cubic(p1,p2,w):
    h=lambda p:np.array([0,0,-p[1],p[0]],dtype=object)
    x,y=h(p1),h(p2);P=np.array(p1+(0,0),dtype=object);Q=np.array(p2+(0,0),dtype=object)
    k=P+Q;w=np.array(tuple(w)+(0,0),dtype=object);a=conn(P,x);b=conn(Q,y)
    # Contract the two Christoffel lower slots with the third TT screen.
    ax=sum(w[i]*w[j]*a[i,j] for i in range(4) for j in range(4));bx=sum(w[i]*w[j]*b[i,j] for i in range(4) for j in range(4))
    second=-x*(cov(x)@bx)-y*(cov(y)@ax)
    assert cov(k)@w==0 and all(sum(a[i,j,i] for i in range(4))==0 for j in range(4))
    aw=sum(w[i]*a[i] for i in range(4));bw=sum(w[i]*b[i] for i in range(4))
    return cov(k)@second-2*sum(aw[i,j]*bw[j,i] for i in range(4) for j in range(4))
def ghost_frame():
    L=[sl(nullbasis(i)) for i in range(2)];D=[sl(nullbasis(i,True)) for i in range(2)]
    ker,n=fmpz_mat(np.vstack(L).tolist()).nullspace()
    R=np.array([[int(ker[i,j]) for j in range(n)] for i in range(32)],dtype=np.int64)
    B=reduce(np.matmul,G[5:10],EYE);U=D[0]@D[1]@R
    first=[q@R for q in D];blocks=[]
    for p in [(1,0),(0,1),(3,-2)]:
        hard=p[0]*L[0]+p[1]*L[1];variation=-p[1]*D[0]+p[0]*D[1]
        assert not (R.T@B@variation@U).any()
        for v in first:
            a=R.T@B@variation@v;b=U.T@B@hard@v
            if b.any():
                i,j=map(int,np.argwhere(b!=0)[0]);ratio=F(int(a[i,j]),int(b[i,j]));blocks.append(ratio)
                assert np.array_equal(a*ratio.denominator,b*ratio.numerator)
            else:assert not a.any()
    assert len(set(blocks))==1
    return str(blocks[0])
def main():
    controls();seen=set();count=0
    v=list(product(range(-2,3),repeat=2))
    for p,q in product(v,repeat=2):
        z=area(p,q)
        if not z:continue
        k=tuple(-a-b for a,b in zip(p,q));w=(0,F(1,k[0])) if k[0] else (F(-1,k[1]),0)
        for t in (0,2):
            u=tuple(a+t*b for a,b in zip(w,k));assert area(k,u)==1
            seen.add(cubic(p,q,u)/z**2)
        count+=1
    assert len(seen)==1 and 0 not in seen
    print(json.dumps(dict(independent_pairs=count,gauge_representatives=2,ricci_cubic_over_area_squared=str(seen.pop()),
             scalar_creator_ratio_unnormalized_Witt_operators=ghost_frame()),indent=2))
if __name__=='__main__':main()
