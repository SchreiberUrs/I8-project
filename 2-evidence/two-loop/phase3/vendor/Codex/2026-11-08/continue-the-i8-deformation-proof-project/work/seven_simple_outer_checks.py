"""Five-plane conjugacy on the upper septimal pair/triple cuts, in six-plane variables."""
from itertools import combinations
from math import prod
import json,random
import numpy as np
import seven_extreme_simple as X
import seven_actual_order3_triple as Z
D=X.D;T=X.T;M=X.M;P=X.P;Q=X.Q
J=T.little(7)

def contracted(rows):
    z=np.array(rows,dtype=object)
    out=0*z[0]
    for i in range(5):
        left=[a for a in range(5) if i!=a];h=z[left]@J@z[left].T
        pf=h[0,1]*h[2,3]-h[0,2]*h[1,3]+h[0,3]*h[1,2]
        out+=(-1)**i*pf*z[i]
    return out

def triple_coeff(B):
    A=(0,1,2);outside=tuple(range(3,7))
    val=sum(D.mass(B,z)**3 for z in combinations(outside,2))
    for i in outside:
        # Off cut use the two-body pairing with the fused momentum.
        v=sum(D.mass(B,[j,i]) for j in A);val+=v**3
    return 16*(T.pi(B)+Q(val,3))

def h(z,B):
    return M.S.N.det(np.vstack((B[:,:6],z[0][:6],z[1][:6])))

def triple(B,row):
    if len(row)==2:return h(row,B)
    k=4;out=Q(0)
    for i,j in combinations(range(k),2):
        a,b=[l for l in range(k) if l not in (i,j)]
        out+=(-1)**(i+j-1)*h([row[i],row[j]],B)*(row[a]@J@row[b])
    return out

def run():
    G=M.S.frame(428);p,m,g,a,kap=M.split(G,np.array(list(map(Q,[2,-3,5,7]))))
    db=json.loads((P.root/'seven-actual-order3-pair-428.json').read_text())
    full={int(k):Q(x) for k,x in db['sextic'].items()};rng=random.Random(7713)
    rows=[M.tests(B,rng,5) for B in (p,p,m,m)]
    high=X.extension(p,m,[contracted(z) for z in rows],D.ref(981))[0]/256
    assert high and high==M.read([full],rows,[g,g,a,a],G,kap)[0]
    Fx=T.fixture();l,t=Fx[:2];I=[np.eye(2,dtype=object)]*4;tests=[]
    for n in (2,4):
        rr=[M.tests(B,rng,n) for B in (l,l,t,t)]
        x=triple_coeff(l)*prod(triple(B,v) for B,v in zip((l,l,t,t),rr))/(1 if n==2 else 16)
        assert x and x==Z.read(rr,Fx,I);tests.append(str(x))
    out=dict(pair_degree_20=str(high),triple_degree_8_16=tests,triple_coefficient=str(triple_coeff(l)))
    (P.root/'seven-simple-outer-checks.json').write_text(json.dumps(out,indent=1));print(out)
if __name__=='__main__':run()
