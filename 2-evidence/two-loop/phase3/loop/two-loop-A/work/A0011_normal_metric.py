"""Normalize the two transverse velocity directions against the physical Weyl field.
Then reduce the contracted seven-dimensional trace using the exact Spin6 stabilizer."""
from A0011_normal_coordinates import main as coordinates,W,bw,controls,digest,Q,fmpq_mat
from A0011_normal_sewing import Dual,du,wdg,antis
from A0011_source_frame import complement
from A0011_six_normal import Scalars,O
from B5_soft_clifford_modules import G,vops
from fractions import Fraction
from pathlib import Path
from math import prod
from itertools import combinations
import numpy as np,json
def mat(x):return fmpq_mat([[str(v) for v in row] for row in x])
def evaluate(forms,rights,choices):
    return prod(a@(R[:,1] if i==0 else -R[:,0]) for a,R,i in zip(forms,rights,choices))
def main():
    controls();co=coordinates();I=np.eye(7,dtype=int).astype(object)
    g=I*0;g[6,6]=1
    for i in range(3):g[i,i+3]=g[i+3,i]=Q(1,2)
    assert all(np.array_equal(G[i]@G[j]+G[j]@G[i],2*g[i,j]*np.eye(8,dtype=int)) for i,j in np.ndindex(7,7))
    assert all(not np.any(a.T@g+g@a) for a in vops)
    pp=I[:,6];qq=I[:,0]-I[:,3]
    assert pp@g@pp==1 and qq@g@qq==-1 and not pp@g@qq
    A=np.outer(pp,pp@g);B=-np.outer(qq,qq@g)
    assert np.array_equal(B,np.outer(qq,qq)/2) and np.array_equal(B@B,B)
    sym=[(np.outer(I[:,i],I[:,j])-np.outer(I[:,j],I[:,i]))@g for i,j in combinations(range(6),2)]
    units=[np.outer(a,b) for a in I for b in I]
    M=mat(np.array([[v for X in sym for v in (X@E-E@X).flat] for E in units],object).T)
    assert M.rank()==47 and all(not np.any(R@A-A@R) for R in sym)
    for X in (A,I-A):assert np.trace(X)==np.trace(A@X)+6*np.trace(B@X)
    dt=Dual(0,1);records=[]
    for rs in ((4,-4),(2,3),(-1,2),(4,-3)):
        l=[Q(0),Q(1)];r=list(map(Q,rs));a=complement(r,Scalars);b=complement(l,Scalars)
        L=np.column_stack(([0,1,0,0],[0,0,*r])).astype(object)
        Y=L.copy();Y[0,0]+=dt
        for label,sg in [('parallel',1),('perpendicular',-1)]:
            D=np.column_stack(([0,0,sg*a[0],sg*a[1]],[*b,0,0])).astype(object)
            plus=L+D*dt;minus=L+(D if sg==1 else -D)*dt
            T=O.T@minus
            assert np.array_equal(wdg(T[:,0],T[:,1]),antis(plus[:,0],plus[:,1]))
            # A linearized trace-free Weyl component can be written as the product
            # of two upper and two lower curvature spinors; polarize separately.
            count=0
            for k in (1,2,5):
                u=np.array([k,k+1,-1,3],object);v=np.array([3,k-5,2,k+1],object)
                fs=[u,u,v,v];dirs=[1,1,sg,sg]
                dy=sum(d*evaluate(fs,[Y]*4,[int(i==j) for i in range(4)]) for j,d in enumerate(dirs))
                dz=evaluate(fs,[plus,plus,minus,minus],[0]*4)
                assert du(dy).b==du(dz).b
                count+=int(bool(du(dz).b))
            assert count;records.append([list(rs),label,count])
    return dict(parallel_split=co['parallel_all_lowerings'],perpendicular_split=co['perpendicular_opposite_lowerings'],
        graph_convention='The positive geometric tau and sigma derivatives equal the corresponding y lowerings. The annihilating graph pairs positive y with negative tau or sigma.',
        weyl_nonzero_checks=records,spin6_commutant_dimension=49-M.rank(),split_metric=[[str(q) for q in z] for z in g],
        trace='one parallel contraction plus three times the perpendicular row difference against the perpendicular directional derivative, after fixing the marked 5-plane normal',
        inputs={p.name:digest(p) for p in (Path(__file__),W/'A0011-normal-coordinates.json',W/'A0011_normal_sewing.py',bw/'B5_soft_clifford_modules.py')})
if __name__=='__main__':print(json.dumps(main(),indent=1))
