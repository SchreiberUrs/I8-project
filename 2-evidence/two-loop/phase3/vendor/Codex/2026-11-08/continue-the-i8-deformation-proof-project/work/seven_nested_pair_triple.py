"""Independent nested 2-subset-3 cofactor comparison on rank-six conserved momenta."""
from itertools import combinations
from math import prod
import json,random
import numpy as np
import seven_six_dimensional_triple_map as T
M=T.M;P=M.P;Q=M.Q

def split_leg(p,m,a,g,scales):
    s,c=(p[:,:2]@g).T
    b=c-a
    t=M.vol(s,a,b)
    u,v=M.comp(t,M.anti(s,a)),M.comp(t,M.anti(s,b))
    r,e=scales
    plus=np.column_stack((r*s,a/r,r*s,b/r,p[:,2:]))
    minus=np.column_stack((e*t,u/e,e*t,v/e,m[:,2:]))
    gp=M.coords(p[:,:2],np.column_stack((r*s,c/r)))
    gm=M.coords(m[:,:2],np.column_stack((e*t,(u+v)/e)))
    assert M.S.N.det(gp)==M.S.N.det(gm)==1
    k=1/(r*e)
    assert np.array_equal(M.vol(plus[:,0],plus[:,1],plus[:,3]),k*minus[:,0])
    for z in (plus,minus):
        assert not np.any(z@T.little(z.shape[1]//2)@z.T)
    return plus,minus,gp,gm,k

def pair(rows,g):
    rows=np.array(rows,dtype=object)
    d=rows[:,0]-rows[:,2]
    i=next(i for i,v in enumerate(d) if v)
    out=[]
    for j,x in enumerate(rows):
        if i==j:continue
        z=x-rows[i]*(d[j]/d[i])
        out.append(np.concatenate((np.array([z[0],z[1]+z[3]])@P.reverse(g),z[4:])))
    return (-1)**i*d[i],out

def rank(z):
    return len(P.rref([[b[i,0]*b[j,1]-b[j,0]*b[i,1] for i,j in combinations(range(4),2)] for b in np.hsplit(z,z.shape[1]//2)])[1])

def main():
    _,_,lp,lm,R,l,t=T.fixture()
    I=np.eye(2,dtype=object)
    p6,m6,g6,a6,k6=split_leg(lp,lm,np.array(list(map(Q,[3,1,-4,6]))),I,(Q(3,2),Q(4,5)))
    p7,m7,g7,a7,k7=split_leg(p6,m6,np.array(list(map(Q,[2,-5,4,3]))),T.J2,(Q(-3),Q(5,7)))
    assert [rank(z) for z in (p6,m6,p7,m7)]==[5,5,6,6]
    masses=[M.S.N.det(np.column_stack((T.block(p7,i),T.block(p7,j)))) for i,j in combinations(range(3),2)]
    assert masses[0]==0 and masses[1]==-masses[2] and masses[1]
    rng=random.Random(6107);receipt=[]
    for n in (2,3,4):
        low=[];low2=[];fold=[];tr=[]
        for B,A,C,D in ((p7,lp,g7,g6),(p7,lp,g7,g6),(m7,lm,a7,a6),(m7,lm,a7,a6)):
            rows=M.tests(B,rng,n)
            h,u=pair(rows,C)
            h2,v=pair(u,D)
            fold.append(h*h2)
            assert all(not any(A@T.little(5)@z) for z in v)
            low.append([z@T.little(5)@R.T@(-T.J2) for z in v])
            H,w=T.fuseslot(rows,B,A,R,I)
            tr.append(H);low2.append(w)
        val=k7*k7*k6*k6*prod(fold)*T.fivebody(l,t,low)[2]
        alt=-prod(tr)*T.fivebody(l,t,low2)[2]/(masses[1]*masses[2])
        assert alt==val and val,(n,alt,val)
        receipt.append(dict(degree=4*n,seed=str(val),exchange=0))
    data=dict(ranks=[rank(z) for z in (p6,m6,p7,m7)],left_pair_masses=list(map(str,masses)),kappas=list(map(str,[k7,k6])),tests=receipt)
    (P.root/'seven-nested-pair-triple.json').write_text(json.dumps(data,indent=2))
    print(data)

if __name__=='__main__':main()
