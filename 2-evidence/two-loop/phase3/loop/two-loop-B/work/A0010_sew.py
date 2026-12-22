"""Ordinary Slater probes and the 5D physical cubic on a pair divisor.
A common isotropic two-row residual detector tests the actual central
quartic of the six-wave amplitude in one pass, for GX and all eight h's.
"""
from pathlib import Path
from contextlib import redirect_stdout
from io import StringIO
from functools import cache
from fractions import Fraction as F
from itertools import combinations
from math import prod
import json,sys,numpy as np
from A0010_angular import J,O,pf,momentum,det4,angular,angular_vector,fixture,mat,shell
from A0006_benchmark import controls
arc=Path(__file__).resolve().parents[3]/'vendor/Codex/2026-11-08/continue-the-i8-deformation-proof-project/work'
sys.path.insert(0,str(arc))
with redirect_stdout(StringIO()):
    import seven_mhv_global as M
V=M.V;P=M.P
@cache
def coefficients():
    chi=Path(__file__).resolve().parents[3]/'work/two-loop/chi9-seven'
    a=json.loads((chi/'SEXTIC-HOMOGENEOUS-KERNEL.json').read_bytes())
    sol,_=V.V.inputs();cols=[list(sol)]+[[F(v) for v in r] for r in a['kernel']]
    tab=V.J.tables();start=len(tab[0])+len(tab[1]);features=[]
    for index,(degree,word) in enumerate(tab[2],start):
        if degree==4:
            features.append(([v[index] for v in cols],[(k,V.C.pm(t)) for k,t in word]))
    return features
def drop(rows,lin,n):
    # Return the determinant of the chosen evaluations and their kernel rows.
    # All operations act on the ordered test (in particular on its orientation).
    rows=np.array(rows,dtype=object,copy=True);lin=np.array(lin,dtype=object,copy=True)
    h=F(1)
    for i in range(n):
        k=next((j for j in range(i,len(rows)) if lin[j,i]),None)
        if k is None:return 0,rows[:0]
        if k!=i:
            rows[[i,k]]=rows[[k,i]];lin[[i,k]]=lin[[k,i]];h=-h
        d=lin[i,i];h*=d
        for j in range(i+1,len(rows)):
            t=F(lin[j,i])/d
            if t:lin[j]-=t*lin[i];rows[j]-=t*rows[i]
    return h,rows[n:]
def central(L,rows):
    # The same ordinary test on all four 5D flavours. Physical central
    # weights are homogeneous quartics on isotropic residual two-planes.
    JL=np.kron(np.eye(6,dtype=int),J)
    h,R=drop(rows,rows@JL@L.T,4)
    if not h:return [F(0)]*9
    assert R.shape==(2,12) and not np.any(R@JL@R.T)
    # The detector coordinate used by V.vectors is a residual covector.
    # Evaluating the full wedge on test rows uses J to identify the two.
    add=R
    LI,dl=V.integers(L);RR,dr=V.integers(add)
    # V.vectors uses a canonical auxiliary form on the first four spin rows.
    # Its project archive order is J on pairs (01),(23).
    vec=V.vectors(LI,RR,(0,1));scale={k:dl**n*dr**2 for k,n in zip('TCDE',(4,6,8,8))}
    forms={k:np.array([F(x,scale[k]) for x in a],dtype=object) for k,a in vec.items()}
    pp=[momentum(L[:,2*i:2*i+2]) for i in range(6)];ss=[pf(x+y) for x in pp for y in pp]
    forms['s']=np.array(ss,dtype=object);vals=[F(0)]*9
    for cc,word in coefficients():
        coeff=np.ones(720,dtype=object)
        for k,pm in word:coeff*=forms[k][pm]
        value=sum(coeff)
        if value:
            for i,q in enumerate(cc):vals[i]-=q*value
    for A in V.J.tri[:10]:
        B=tuple(i for i in range(6) if i not in A)
        sides=[[ss[6*i+j] for i,j in combinations(side,2)] for side in (A,B)];m=sum(sides[0])
        assert m==sum(sides[1]) and m
        src=sum(2*prod(q)-m*sum(x*y for x,y in combinations(q,2)) for q in sides)
        vals[0]-=src*sum(forms['T'][36*i+6*j+k]**4 for i,j,k in (A,B))/(2*m)
    return [v*h**4 for v in vals]
def align(b,i,j):
    A,bj=b[i],b[j];ker=P.kernel(np.column_stack((A,-bj)))
    assert len(ker)==1
    gs=[]
    for x in [ker[0][:2],ker[0][2:]]:
        c=np.array([0,F(1)/x[0]] if x[0] else [-F(1)/x[1],0],dtype=object)
        gs.append(np.column_stack((x,c)))
    a,c=(A@gs[0]).T;b0,d=(bj@gs[1]).T
    assert np.array_equal(a,b0)
    keep=[k for k in range(7) if k not in (i,j)]
    L=np.column_stack([a,c+d]+[v for k in keep for v in b[k].T])
    return gs,L,keep,c@O@d
def fused(X,i,j,gs,keep):
    u,v=X[:,2*i:2*i+2]@gs[0],X[:,2*j:2*j+2]@gs[1]
    raw=np.column_stack((u[:,0],u[:,1]+v[:,1],*[col for k in keep for col in X[:,2*k:2*k+2].T]))
    return drop(raw,(u[:,0]-v[:,0]).reshape(-1,1),1)
def slater(y):
    # In 4D, read the hard third negative word and the three high negative
    # words after low->sum y_i high_i. Half Fourier in four species gives
    # the common Lagrangian graph in seven 5D little doublets.
    I=np.eye(14,dtype=int).astype(object);h=[I[0],I[2],I[5]]
    hs=(3,4,5);lo=6
    return np.array(h+[I[2*j+1]+v*I[2*lo+1] for j,v in zip(hs,y)]
                       +[I[2*lo]-sum((v*I[2*j] for j,v in zip(hs,y)),0*I[0])],dtype=object)
def main():
    controls()
    # Fix the residual-covector convention against the exact archived MHV
    # evaluator and the independently recovered nine extreme-helicity rows.
    fits=json.loads((Path(__file__).parent/'A0010-graviton-lower.json').read_bytes())['fits']
    testing=[]
    for seed in (137,142):
        l,t=M.m.frame(6,seed);L=np.column_stack([M.T.four(l,t)[:,k] for k in range(12)])
        I=np.eye(12,dtype=int).astype(object);X=np.array([I[2*i+(i in (0,1))] for i in range(6)],dtype=object)
        val=central(L,X);bb=M.bases(t)
        expected=[sum(F(z)*b for z,b in zip(f,bb))*M.m.br(l[0],l[1])**8 for f in fits]
        assert val==expected,(val,expected)
        testing.append([str(x) for x in val])
    return dict(MHV_checks=18,values=testing)
if __name__=='__main__':print(json.dumps(main(),indent=2))
