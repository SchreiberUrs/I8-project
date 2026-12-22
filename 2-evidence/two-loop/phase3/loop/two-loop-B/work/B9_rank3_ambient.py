"""Invariant projective cohomology on the ambient rank-three first-normal symbol."""
from B9_rank3_strict import Mat,E,gamma,axis,join,W,sha256,json
from itertools import product,combinations,permutations
from pathlib import Path

def bw(d,r):
    z=[d+2,r+1]
    if not all(z) or abs(z[0])==abs(z[1]):return None
    n=0
    while z[1]<0 or z[0]<z[1]:
        if z[1]<0:z[1]=-z[1]
        else:z=z[::-1]
        n+=1
    return n,(z[0]-2,z[1]-1)
def tangent():
    # Directly compute the five-vector annihilator, and the image, at nonzero spin parameters.
    ids=(0,8,16,24);vac=join([axis(32,j) for j in ids]);mats=[]
    for p in (E[3],E[4],E[8],E[9],E[10]):
        A=gamma(p)*vac;small=Mat([[A[i,j] for j in range(4)] for i in ids]);assert A==vac*small;mats.append(small)
    samples=0
    for v in product((-1,0,1),repeat=4):
        if not any(v):continue
        column=Mat(4,1,list(v));A=join([m*column for m in mats]);assert A.rank()==3
        samples+=1
    return samples
def run():
    rows={}
    for m in range(4,11):
        t=m-3;M=m-4;delta=26-2*m;possible=[]
        for k in range(4):
            d=delta+1-t-3*k
            for D in range(delta+M+1):
                a=D-k;holes=D-delta+k
                if a<0 or not 0<=holes<=M:continue
                for r in range(a+t+1):
                    if bw(d,r)==(k,(0,0)):possible.append([k,D,a,holes,r])
        rows[m]=possible
        assert m in (9,10) or not possible
        if m==10:assert all(k==0 and D>=6 for k,D,a,h,r in possible)
        if m==9:assert all(k==2 and r==1 for k,D,a,h,r in possible)
    matches=[(k,d,r) for d in range(-9,7) for r in range(13) for k in range(4) if bw(d,r)==(k,(0,0))]
    assert sorted(matches)==[(0,0,0),(1,-1,1),(2,-3,1),(3,-4,0)]
    f=W/'B9-rank3-ambient.json'
    f.write_text(json.dumps(dict(clifford_flags=tangent(),BWB_trivial=sorted(matches),candidates=rows,
        inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),W/'B9_rank3_strict.py')}),separators=(',',':'))+'\n')
    print(rows,sha256(f.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':run()
