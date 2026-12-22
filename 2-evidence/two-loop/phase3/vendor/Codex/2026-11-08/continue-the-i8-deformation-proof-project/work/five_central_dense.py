"""Reconstruct all 55 harmonic coordinates, over Q, using a fixed noncoplanar frame."""
from itertools import combinations_with_replacement
from pathlib import Path
import random,json,sys,time
import five_central_lower as L
import five_central_pencil as N
P=L.P;Q=L.Q;np=L.np
def frame(seed):
    U,K,D,*_=P.frames.frame(seed);La=np.array(U[0]+U[1]+U[2],dtype=object)
    R=(D-K@P.reverse(La@K)@(La@D)).T@P.J.T
    assert not np.any(La@P.J@R.T) and np.array_equal(R@P.J@R.T,L.J)
    return np.array([[Q(x) for x in row] for row in np.vstack((La,R))],dtype=object)
def choose():
    mons=[x for x in combinations_with_replacement(range(5),4) if not (0 in x and 4 in x)]
    piv={};points=[];rng=random.Random(8135);p=1009
    while len(points)<55:
        a,b,c=(rng.randint(-3,3) for _ in range(3));v=np.array([1,b,c,-a,a*c-b*b],dtype=np.int64)
        z=np.array([v[list(w)].prod()%p for w in mons])
        for j,u in piv.items():z=(z-u*z[j])%p
        ids=np.flatnonzero(z)
        if len(ids):
            j=int(ids[0]);piv[j]=z*pow(int(z[j]),-1,p)%p;points.append([a,b,c])
    return mons,points
def Z(G,x):
    a,b,c=x
    # A generic SL2 mixing of the rows keeps their unit area.
    U=np.array([[1,0,a,b],[0,1,b,c]],dtype=object)@G[4:]
    return np.vstack((G[:4],U[0]+2*U[1],U[1]))
def get(G,pt,shift,child):
    sol=N.regular_call(lambda j:N.central(Z(G,pt),j,child),shift)
    assert not sol[2];return sol[0],sol[1]
def main(seed,n):
    G=frame(seed);mons,pts=choose();path=P.root/f'five-central-dense-{seed}.json'
    rec=json.loads(path.read_text()) if path.exists() else dict(frame=seed,values=[])
    for i in range(len(rec['values']),min(n,55)):
        ts=time.monotonic();x,y=get(G,pts[i],71+i,214)
        rec['values'].append(dict(point=pts[i],seed=str(x),exchange=str(y)))
        path.write_text(json.dumps(rec,indent=1))
        print('dense frame',seed,'point',i+1,'seconds',round(time.monotonic()-ts,1),flush=True)
    if n>=55:
        M=[]
        for a,b,c in pts:
            vs=[1,b,c,-a,a*c-b*b];M.append([L.G.prod(vs[i] for i in w) for w in mons])
        arr=P.reverse(np.array(M,dtype=object))@np.array([[Q(v['seed']),Q(v['exchange'])] for v in rec['values']],dtype=object)
        x,y=get(G,(5,6,-7),331,122);a,b,c=5,6,-7;vs=[1,b,c,-a,a*c-b*b]
        assert list(np.array([L.G.prod(vs[i] for i in w) for w in mons],dtype=object)@arr)==[x,y]
        rec.update(monomials=mons,coefficients=[[str(x),str(y)] for x,y in arr],extra_check=[str(x),str(y)])
        path.write_text(json.dumps(rec,indent=1))
if __name__=='__main__':main(*map(int,sys.argv[1:]))
