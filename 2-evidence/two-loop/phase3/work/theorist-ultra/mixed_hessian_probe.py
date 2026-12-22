"""Relax the two-Poisson equations to arbitrary mixed Hessians; retain the same endpoint polynomial."""
from lagrangian_exact_detector import calc,COMMON
from clebsch_jet_probe import np,hc,inds,pairs,dual,sgn
from clebsch_upper_projection import Projection,pf,gz,pivots
from math import factorial
from time import monotonic
import sys
P=1009
def jets(n,first,closed):
    rng=np.random.default_rng(2659+173*first);jets=[]
    single={I:rng.integers(-2,3,n,dtype=np.int64) for d in range(2,9) for I in inds(d)}
    for d in range(7):
        T=np.zeros((n,len(inds(d)),6),np.int64)
        for i,I in enumerate(inds(d)):
            for j,(a,b) in enumerate(pairs):
                if a%2!=b%2:
                    val=single[tuple(sorted(I+(a,b)))]*(1 if a%2==0 else -1) if closed else rng.integers(-2,3,n,dtype=np.int64)
                    T[:,i,dual[j]]=val*int(sgn[j])*factorial(d)
        jets.append(T)
    return jets
def run(n,closed):
    A=[];Y=[];st=monotonic()
    for i in range(0,n,12):
        a=calc(jets(min(12,n-i),i,closed),P)*pow(COMMON,-1,P)%P
        A.append(a[:,:-1]);Y.extend(a[:,-1]*pow(80,-1,P)%P)
    A=np.vstack(A);pr=Projection(P);y=np.asarray(Y)
    L=np.array([[int(x)%P for x in row['coeff']] for row in gz('morning-affine-tests')['rows']],np.int64)
    M=np.vstack((np.column_stack((A@pr.K%P,A@pr.ys%P)),np.column_stack((-L@pr.GK%P,L@(pr.u0-pr.G@pr.ys%P)%P))))
    star=np.array([pf(s,P) for s in gz('local-data')['particular']],np.int64)
    m=np.column_stack((M,np.r_[y,np.zeros(len(L),np.int64)],np.r_[A@star%P,np.zeros(len(L),np.int64)]))
    cols=pivots(m,P)[0]
    print('mixed Hessian',closed,n,'binary rank',len(pivots(A,P)[0]),'rank',len(cols),'independent source and star',375 in cols,376 in cols,'source equals star',np.array_equal(y,A@star%P),'elapsed',round(monotonic()-st,1))
if __name__=='__main__':run(int(sys.argv[1]),'--raw' not in sys.argv)



