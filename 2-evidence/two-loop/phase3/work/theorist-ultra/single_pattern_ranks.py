"""Separate symmetry types of the lowest-footprint quadratic single-shear spectra."""
from first_shear_orders import pars,raw,P,np,Projection,pivots
from shear_dag import evaluate
from time import monotonic
import sys
def run(n,pat):
    pr=Projection(P);Z=[];st=monotonic()
    for j in range(0,n,12):
        samples=[]
        for i in range(j,min(n,j+12)):
            K,C,T=pars(i,(2,3),False)
            for side in range(2):
                for k,q in enumerate(K[side]):
                    power=int(k<pat[side]);q[side]+=power-T[side][k];T[side][k]=power
            samples.append((K,C,T))
        a,y=evaluate(raw(samples,2));Z.extend(np.column_stack((a[2],y[2])))
    A=np.asarray(Z);b,u=pr.project(A[:,:-1]);p=pivots(np.column_stack((b,u,A[:,-1])),P)[0]
    print('active shifted modes',pat,'raw',len(pivots(A[:,:-1],P)[0]),'upper incl source',len(p),'separates',430 in p,'seconds',round(monotonic()-st,1),flush=True)
if __name__=='__main__':
    for t in sys.argv[2:]:run(int(sys.argv[1]),tuple(map(int,t)))

