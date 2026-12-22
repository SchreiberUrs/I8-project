"""Actual order-three septimal 3|4 residues of the mixed quartic source."""
import random,json
from math import prod
import numpy as np
import seven_six_dimensional_triple_map as T
P=T.P;Q=T.Q

def read(rows,Fx,gs):
    p,m,l,t,R,la,ta=Fx
    vals=[T.fuseslot(row,B,Z,R,g) for row,B,Z,g in zip(rows,[p,p,m,m],[l,l,t,t],gs)]
    h=-prod(h for h,z in vals)
    if not h:return 0
    cl,r4,D=T.fivebody(la,ta,[z for h,z in vals])
    return h*(D+T.pi(p)*r4)

def main():
    F=T.fixture();rng=random.Random(883);I=[np.eye(2,dtype=object)]*4
    gs=[np.array([[2,1],[1,1]],dtype=object)]*2+[np.array([[1,-2],[1,-1]],dtype=object)]*2
    vals=[]
    for n in (2,3,4):
        rows=[T.M.tests(B,rng,n) for B in (F[0],F[0],F[1],F[1])]
        x=read(rows,F,I);assert x and x==read(rows,F,gs)
        for j,B in enumerate((F[0],F[0],F[1],F[1])):
            for k in range(n):rows[j][k]+=B[k]*Q(4,3)
        assert x==read(rows,F,I);vals.append(str(x))
    out=dict(coefficient='lambda*c',degrees=[8,12,16],reads=vals,quartic_pi=str(T.pi(F[0])))
    (P.root/'seven-actual-order3-triple.json').write_text(json.dumps(out,indent=1));print(out)
if __name__=='__main__':main()
