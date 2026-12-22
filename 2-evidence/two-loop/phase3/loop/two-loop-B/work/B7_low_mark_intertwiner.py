"""The B0 low-mark ordinary tester in the transported five-plane little frame."""
from fractions import Fraction as F
from math import comb,factorial
from pathlib import Path
from hashlib import sha256
from itertools import product
from collections import Counter
import json,numpy as np
W=Path(__file__).resolve().parent
def run():
    src=W/'B6-3321-r0-c0.npy';a=np.load(src,allow_pickle=False)
    raw=[]
    for k,c in a:
        fs=[int(k)>>(8*f)&255 for f in range(4)]
        marks=[w&3 for w in fs]
        assert sorted(marks) in ([1,1,1,3],[0,1,1,1])
        raw.append([int(k),str(F(int(c),840))])
    assert len(a)==24
    O=np.kron(np.eye(2,dtype=int),np.array([[0,1],[-1,0]]))
    N=np.zeros((4,4),int);N[0,1]=1
    assert not np.any(N.T@O+O@N) and not np.any(N@N)
    flags=[(1,2),(3,-2),(-1,3)];checks=0
    for b,c in flags:
        L=np.array([[0,0],[1,0],[0,b],[0,c]])
        T=L.T@N.T@O@L
        assert np.array_equal(T,[[1,0],[0,0]])
        for z in (-2,0,1,4):
            G=np.eye(4,dtype=int)+z*N
            assert np.array_equal(G.T@O@G,O)
            assert np.array_equal(G@L,L+z*N@L)
        for G in (np.array([[1,2],[0,1]]),np.array([[1,0],[3,1]]),np.array([[2,1],[1,1]])):
            M=L@G;h=np.array([1,0])@G
            assert np.array_equal(M.T@N.T@O@M,np.outer(h,h))
            for v in ((1,0),(0,1),(2,-3)):
                col=np.array(v);k=h@col
                assert (col@M.T@N.T@O@M@col)*k**3==k**5
                checks+=1
    assert F(comb(5,2)*factorial(2)*factorial(3),factorial(5))==1
    s=W/'B7-small-velocity.json';doc=json.loads(s.read_bytes())
    assert not doc['groups']['3321'][0]['z']
    p=W/'B7-low-mark-intertwiner.json'
    p.write_text(json.dumps(dict(transport_generator=N.tolist(),screen_convention='T_ij=Omega(N L_i,L_j)',screen_T=[[1,0],[0,0]],
        raw_ordinary_rational_rows=raw,normalized_divided_power_ratio=1,polarized_checks=checks,
        inputs={q.name:sha256(q.read_bytes()).hexdigest() for q in (src,s,Path(__file__),W/'B6_normal.py',W/'B6_ordinary_3321.py')}),indent=1)+'\n')
    print('low marked tester',len(raw),checks,sha256(p.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':run()

