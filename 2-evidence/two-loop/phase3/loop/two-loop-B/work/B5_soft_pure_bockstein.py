"""A quadratic-polynomial homotopy for the k=1 dual quotient over Q."""
from B5_soft_clifford_modules import *
from B5_soft_tate_weights import nmod_mat
from flint import fmpq_mat
def run():
    A=diff('small',0);D=diff('small',1)
    A=(A+P//2)%P-P//2;D=(D+P//2)%P-P//2
    for id0,q in enumerate((A,D)):
        X=mod('small',id0);Y=mod('small',id0+1)
        assert all(np.array_equal(Y.C@x,d@X.C) for x,d in zip(q,X.rawD))
    b=fmpq_mat(B.tolist())
    def maps(c):
        x=fmpq_mat(np.einsum('i,ijk->jk',c,A).tolist())
        y=fmpq_mat(np.einsum('i,ijk->jk',c,D).tolist());f=int(c@B@c)
        return x,y,f
    top=eye(8)
    x,y,f=maps(top[0]+top[7]);H=(x.transpose()*b*x)/f
    h=H.inv()
    for c in [*top,*[top[i]+top[j] for i,j in combinations(range(8),2)]]:
        x,y,f=maps(c);u=h*x.transpose()*b;v=b.inv()*y.transpose()
        assert u*x==f*fmpq_mat(eye(7).tolist()) and y*v==f*fmpq_mat([[1]])
        assert x*u+v*y==f*fmpq_mat(eye(8).tolist())
    print('quadratic homotopy over Q on 7,8,1; 36 polarization nodes; vector metric determinant',H.det(),flush=True)
if __name__=='__main__':run()

