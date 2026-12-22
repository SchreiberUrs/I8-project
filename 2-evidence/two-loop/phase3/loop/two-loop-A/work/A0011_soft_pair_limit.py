"""Obstruction to a separately supersymmetric regular numerator for a single quintic pair pole.
A soft leg with zero spin columns has an unbroken little SL(2). A polynomial
quartic in a single repeated residual tester cannot have the nonzero sewn limit."""
from A0011_quintic_cut import T,S,N,J,O,Q,weights,coeff,pair,angular_vector,W,controls
from itertools import combinations
from hashlib import sha256
from pathlib import Path
import numpy as np,json
def point(seed):
    l,r=T.m.frame(5,seed);parent=T.four(l,r)
    change=np.array([[1,1],[1,2]],dtype=object);s,b=(parent[:,:2]@change).T
    c=angular_vector(s,(2,-3,5,-1));kap=c@O@b;assert kap and not s@O@c
    ji=T.little(6);mat=parent[:,2:]@T.little(4)
    piv=next(ix for ix in combinations(range(8),4) if N.det(mat[:,ix]))
    C=N.inv(mat[:,piv])@c
    def arc(t,v):
        P=np.column_stack((t*s,t*c,s,b-t*t*c,parent[:,2:]))
        det=np.zeros(12,dtype=object);det[0]=v
        for k,u in zip(piv,C):det[4+k]=t*v*u
        assert not np.any(P@ji@P.T) and not np.any(P@ji@det)
        assert all(not z[:,0]@O@z[:,1] for z in np.hsplit(P,6))
        return P,det
    co=coeff(l,r)
    assert weights([[]]*4)==[0,0,48]
    expected=[-12*kap**2*v[2] for v in co];assert all(expected)
    trials=[]
    for t,v in [(1,1),(2,1),(-1,1),(Q(1,3),2),(Q(-2,5),3)]:
        t,v=Q(t),Q(v);P,det=arc(t,v);ds=[[det] for _ in range(4)]
        out=pair(P,ds);assert out==pair(P,ds,True)==[v**4*w for w in expected],(out,expected)
        trials.append(dict(t=str(t),tester_scale=str(v),residue=list(map(str,out))))
    # At t=0 little g=diag(2,1/2) fixes P (including the hard spectators)
    # and takes the tester at scale 1 to the one at scale 2.
    P,d1=arc(Q(0),Q(1));P2,d2=arc(Q(0),Q(2));G=np.eye(12,dtype=object)
    G[0,0]=2;G[1,1]=Q(1,2)
    assert np.array_equal(G@ji@G.T,ji) and np.array_equal(P@G,P2)
    assert np.array_equal(d1@G,d2) and np.array_equal(P,P2)
    return dict(seed=seed,kappa=str(kap),constant_for_unit_tester=list(map(str,expected)),cut_values=trials)
def main():
    controls();w=[point(seed) for seed in (132,137)]
    C=[[Q(x) for x in z['constant_for_unit_tester']] for z in w]
    d=C[0][0]*C[1][1]-C[0][1]*C[1][0];assert d
    return dict(degeneration='p_i=(t s,t c); p_j=(s,b-t^2 c); fixed four spectators; merged momentum s wedge b',
                tester='four equal Q-kernel rows, restrictions (v,0) at i and (0,0) at j; spectators O(t)',
                little_scale_at_zero='diag(2,1/2); required equality at v=1 and v=2, sewn difference is 15 times each unit read',
                deductions='No nonzero seed combination has an individually regular little-invariant pair numerator in this chart. Other pair channels also meet the boundary; the full sum is unconstrained by this argument.',
                two_frame_determinant=str(d),frames=w,sha256={p.name:sha256(p.read_bytes()).hexdigest() for p in [Path(__file__),W/'A0011_quintic_cut.py',W/'A0011-quintic-cut.json']})
if __name__=='__main__':print(json.dumps(main(),indent=1))

