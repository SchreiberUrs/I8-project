"""Two competing triple sewings at a central cubic on six-dimensional momenta."""
from itertools import combinations
from math import prod
import json,random
import numpy as np
import seven_nested_pair_triple as N
T=N.T;M=T.M;P=T.P;Q=T.Q

def leaf(s,a,seed,rng):
    l,t=T.m.frame(4,seed);L=T.four(l,t);idx=P.rref(L)[1]
    x=np.column_stack((s,-a,*[[Q(rng.randint(-6,6)) for _ in range(4)] for _ in range(2)]))
    assert M.S.N.det(x)
    return (x@P.reverse(L[:,idx])@L)[:,2:]

def cofactor(z,X,sl,internal):
    V=X[:,sl];rows=np.array(z,dtype=object)
    def h(i,j):return M.S.N.det(np.vstack((V,rows[i,sl],rows[j,sl])))
    hs=[h(0,1),h(0,2),h(1,2)]
    y=hs[0]*rows[2]-hs[1]*rows[1]+hs[2]*rows[0]
    w=-T.J2@M.coords(internal,V@T.little(3)@y[sl])
    direct=M.S.N.det(np.vstack((X,rows))[:,[*range(sl.start,sl.stop),12]])
    h3=w[0]-y[12]
    assert h3==-direct
    return h3

def fixture():
    rng=random.Random(715)
    s,a,b=np.eye(4,dtype=object)[:3];e=-a-b
    t=M.vol(s,a,b)
    ll=leaf(s,a,924,rng);rr=leaf(s,b,331,rng)
    kp=np.column_stack((s,e));km=np.column_stack((t,M.comp(t,M.anti(s,e))))
    p=np.column_stack((ll,rr,kp));m=np.column_stack((T.antis(ll),T.antis(rr),km))
    plus=[np.column_stack((s,u)) for u in (a,b)]
    minus=[np.column_stack((t,M.comp(t,M.anti(s,u)))) for u in (a,b)]
    for B in (p,m):
        assert N.rank(B)==6 and not np.any(B@T.little(7)@B.T)
    return p,m,plus,minus

def main():
    rng=random.Random(719);p,m,plus,minus=fixture()
    ll,rr,kp=p[:,:6],p[:,6:12],p[:,12:]
    pi1,pi2=T.pi(p),T.pi(np.column_stack((rr,ll,kp)))
    assert pi1 and pi2
    rec=[]
    for i in range(6):
        left=[];right=[]
        for B,parents in ((p,plus),(p,plus),(m,minus),(m,minus)):
            rows=M.tests(B,rng,3)
            left.append(cofactor(rows,B,slice(0,6),parents[0]))
            right.append(cofactor(rows,B,slice(6,12),parents[1]))
        assert prod(left)==prod(right) and prod(left)
        rec.append(dict(left=list(map(str,left)),right=list(map(str,right)),seed=str(2*prod(left)*(pi1/pi2+pi2/pi1)),exchange=str(2*prod(left))))
    data=dict(rank=N.rank(p),quartic_pi=list(map(str,(pi1,pi2))),samples=rec)
    (P.root/'seven-double-triples.json').write_text(json.dumps(data,indent=1))
    print(data['quartic_pi'],len(rec),rec[0])

if __name__=='__main__':main()
