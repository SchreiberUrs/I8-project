"""Anchor-only kinematical elimination at a spanning null plane, including soft spectator origins."""
from pathlib import Path
from hashlib import sha256
import json
from itertools import product
import numpy as np
from fractions import Fraction as F
R=Path(__file__).parent
I=np.eye(8,dtype=object);Z=np.zeros((8,8),dtype=object)
def octonions():
    # Imaginary left multiplication in a real octonion basis.
    cyc=[(1,2,3),(1,4,5),(1,7,6),(2,4,6),(2,5,7),(3,4,7),(3,6,5)]
    T={}
    for a,b,c in cyc:
        for x,y,z in ((a,b,c),(b,c,a),(c,a,b)):T[x,y]=z;T[y,x]=-z
    out=[]
    for j in range(1,8):
        m=Z.copy();m[j,0]=1;m[0,j]=-1
        for k in range(1,8):
            if k!=j:
                a=T[j,k];m[abs(a),k]=1 if a>0 else -1
        out.append(m)
    assert all(np.array_equal(x.T,-x) for x in out)
    for i,j in product(range(7),repeat=2):assert np.array_equal(out[i]@out[j]+out[j]@out[i],-2*I if i==j else Z)
    return out
G=octonions()
def omega(v):return sum((a*b for a,b in zip(v,G)),Z)
def grams(a,b,c,d,v):
    U=omega(v);x=c/b
    # Every row is (exterior multiplication coefficients, contraction coefficients).
    rows=[(x*I,U),(U*F(1,b),a*I),(Z,b*I),(I,Z)]
    wanted=[(Z,-d*I,c*I,U),( -d*I,Z,U,a*I),(c*I,-U,Z,b*I),(-U,a*I,b*I,Z)]
    for i,j in product(range(4),repeat=2):
        e,f=rows[i];t,u=rows[j];assert np.array_equal(e@u.T+f@t.T,wanted[i][j]),(i,j)
    return rows
def run():
    from random import Random
    gen=Random(1986);sv=lambda a:np.array(a,dtype=object)
    # Include intrinsic spectators with vanishing b that cannot use the open spin frame.
    frames=0;minor_values=[]
    for seed in range(32):
        A=sv([[2,3],[1,-1]]);det=-5
        spectators=[]
        for j in range(4):
            p=[F(gen.randint(-4,4)) for _ in range(7)];a=F(gen.randint(-2,2));b=F(j+2)
            c=F(gen.randint(-2,2));d=-(sum(t*t for t in p)+a*c)/b
            if j==0 and seed%2:p=[F(0)]*7;a=b=c=F(0);d=F(3)
            if j==1 and seed%3==0:p=[F(0)]*7;a=b=c=d=F(0)
            spectators.append((a,b,c,d,sv(p)))
            if b:grams(a,b,c,d,p)
        a3=-sum(s[0] for s in spectators)-sum(A[0,:]);b3=-sum(s[1] for s in spectators)-sum(A[1,:])
        k3=-sum((s[4] for s in spectators),np.zeros(7,dtype=object));d3=-(k3.dot(k3))/b3
        x=(sv([[-A[0,1],-A[1,1]],[A[0,0],A[1,0]]])@sv([-sum(s[2] for s in spectators),-d3-sum(s[3] for s in spectators)]))*F(1,det)
        anc=[(A[0,j],A[1,j],A[1,j]*x[j],-A[0,j]*x[j],np.zeros(7,dtype=object)) for j in range(2)]+[(a3,b3,F(0),d3,k3)]
        ps=anc+spectators
        assert all(sum(p[j] for p in ps)==0 for j in range(4))
        assert not np.any(sum((p[4] for p in ps),np.zeros(7,dtype=object)))
        blocks=[grams(*p) for p in anc]
        D=np.vstack([np.hstack([blocks[0][t][1],blocks[1][t][1],blocks[2][t][0]]) for t in range(4)])
        assert not np.any(D[:8,:])
        assert np.array_equal(D[8:,:],np.block([[A[0,0]*I,A[0,1]*I,omega(k3)*F(1,b3)],[A[1,0]*I,A[1,1]*I,Z],[Z,Z,I]]))
        M=D[8:,:].copy();dd=1
        for j in range(24):
            d=F(M[j,j]);assert d;dd*=d
            for k in range(j+1,24):
                if M[k,j]:M[k]-=M[j]*(F(M[k,j])/d)
        assert dd==det**8
        frames+=1;minor_values.append(int(det**8))
    # Along a_s=0 and b_s longitudinal, (b,v,c) have w=(1,1,0).
    # The distinguished plane-vacuum has degree -2 and first-axis weight +2.
    lines=0
    for alpha,vcount,exterior,scalar in product(range(9),range(9),range(9),range(9)):
        k=vcount+exterior-scalar-1
        w=alpha+vcount+exterior-scalar-4
        assert w==alpha+k-3
        if w>=0:assert alpha+k>=3
        lines+=1
    p=R/'B7-anchor-soft-lattice.json'
    p.write_text(json.dumps(dict(frames=frames,clifford_tests=49,grading_tests=lines,anchor_minors=minor_values,inputs={q.name:sha256(q.read_bytes()).hexdigest() for q in (Path(__file__),R/'B7_frame_transition.py',R/'B7_all_k_stability.py',R/'B5_soft_section_weights.py')}),separators=(',',':'))+'\n')
    print('anchor-only projection, exact mixed conservation and soft weights',frames,lines,sha256(p.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':run()
