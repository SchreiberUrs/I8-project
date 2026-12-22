"""Balanced two-hard hyperbolic frame and normalized graded hard-pair exchange."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
from hashlib import sha256
import json,numpy as np
R=Path(__file__).resolve().parent
def gf(n):
    # Integral real Clifford involutions; each check is an intertwiner identity
    # on an even/odd pair, independent of the spectator screen dimension.
    X=np.array([[0,1],[1,0]],complex);P=np.diag([1,-1]);id2=np.eye(2);I=1j
    g1=np.kron(X,id2);g2=np.kron(P,X);swap=np.zeros((4,4))
    for a,b in product(range(2),repeat=2):swap[2*b+a,2*a+b]=(-1)**(a*b)
    action=np.kron(id2,P)@swap
    left=g1+I*g2;right=g1-I*g2;vac=np.array([1,0,0,-I])
    assert np.array_equal(left@vac,np.zeros(4)) and np.array_equal(action@vac,vac)
    assert np.array_equal(action@left,I*left@action) and np.array_equal(action@right,-I*right@action)
    assert np.array_equal(left@right+right@left,4*np.eye(4))
    return True
def main():
    coords=[]
    for p,q in product(range(1,6),repeat=2):
        a=F(p*p);b=F(-q*q);H=a+b;S=p+q
        d=F(1,p*S),F(-1,q*S);ep=F(S,2*p),F(S,2*q)
        assert ep==tuple(1-H*x/2 for x in d)
        dot=lambda x,y:a*x[0]*y[0]+b*x[1]*y[1]
        assert dot(d,d)==dot(ep,ep)==0 and dot(ep,d)==1
        # The frame after swapping a,b uses square roots (i q, i p).
        assert (F(-1,q*S),F(1,p*S))==d[::-1]
        assert (F(S,2*q),F(S,2*p))==ep[::-1]
        coords.append([p,q])
    gf(1);samples=[]
    for w in range(0,29,2):
        for ghost in (0,1,2):
            softmu=F(20+ghost+w,2)
            source=20+F(ghost,2);hard=source-softmu
            assert hard==10-F(w,2)
        samples.append([w,int(hard),int(w%4==0)])
    src=R/'B7-five-one-mark-4-check.json';p=R/'B7-five-hard-exchange.json'
    p.write_text(json.dumps(dict(square_root_frames=coords,vacuum='boson metric minus i times fermion metric',hard_modes=samples,inputs={z.name:sha256(z.read_bytes()).hexdigest() for z in (Path(__file__),src,R/'B7-five-zero-check.json')}),separators=(',',':'))+'\n')
    print(sha256(p.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':main()
