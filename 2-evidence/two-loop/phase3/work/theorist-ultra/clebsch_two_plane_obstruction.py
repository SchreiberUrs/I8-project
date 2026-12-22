"""Exact complete specialization to two complementary two-planes, using 15 unisolvent scalar jets on each."""
from enhanced_clebsch_jets import hc,np,calc,system,pivots,flint_types
from clebsch_jet_probe import inds
from fractions import Fraction as Q
from functools import cache
from random import Random
from collections import Counter
from itertools import product
from math import prod
from hashlib import sha256
import json,sys
P=1013
M=[(a,d-a) for d in range(1,8) for a in range(d+1)]
@cache
def monomials(m,i,j,lo=0):
    if not m:return [()] if i==j==0 else []
    if i+j<m or i+j>7*m:return []
    z=[]
    for k in range(lo,len(M)):
        a,b=M[k]
        if a<=i and b<=j:
            z.extend((k,)+u for u in monomials(m-1,i-a,j-b,k))
    return z
def samples():
    A=monomials(8,7,7);B=monomials(8,8,6);ix={m:j for j,m in enumerate(B)}
    mat=np.zeros((len(B),len(A)),np.int64)
    for i,row in enumerate(A):
        for k,c in Counter(row).items():
            a,b=M[k]
            if not b:continue
            v=list(row);v.remove(k);v.append(M.index((a+1,b-1)));v.sort()
            mat[ix[tuple(v)],i]+=c*b
    rng=Random(292357);f=[[rng.randint(-1,1) for m in M] for i in range(128)]
    evals=np.array([[prod(h[k] for k in row) for row in A] for h in f],np.int64)
    mat=np.vstack((mat,evals));idx,R=pivots(mat.T,P);sel=[j-len(B) for j in idx if j>=len(B)]
    assert len(A)==284 and len(B)==269 and len(idx)==284 and len(sel)==15,(len(idx),sel)
    return [f[j] for j in sel],sel
def evaluate(fam):
    A=[];Y=[];sets=[(i,j) for i in range(15) for j in range(15)]
    for s in range(0,len(sets),12):
        batch=sets[s:s+12];f={};g={};zero=np.zeros(len(batch),np.int64)
        for d in range(1,8):
            for I in inds(d):
                f[I]=np.array([fam[i][M.index((I.count(0),I.count(1)))] for i,j in batch],np.int64) if all(v<2 for v in I) else zero
                g[I]=np.array([fam[j][M.index((I.count(2),I.count(3)))] for i,j in batch],np.int64) if all(v>=2 for v in I) else zero
        a,y=calc((f,g),0);A.append(a);Y.extend(y)
    A=np.vstack(A);Y=np.asarray(Y);assert np.array_equal(A.reshape(15,15,787),A.reshape(15,15,787).transpose(1,0,2))
    return A,Y
def run(save=False):
    f,sel=samples();a,y=evaluate(f);T=system(a,y);m=np.asarray(T%P,np.int64);cols=pivots(m[:,:-1],P)[0];rows=pivots(m[:,cols].T,P)[0]
    assert len(rows)==len(cols);Z,R=flint_types()
    vc=R(Z(T[rows][:,cols].tolist())).solve(R(Z([[int(T[i,-1])] for i in rows])),algorithm='dixon')
    num,den=vc.numer_denom();w=[int(num[i,0]) for i in range(len(cols))];den=int(den)
    assert all(sum(t*row[k] for t,k in zip(w,cols))==den*row[-1] for row in T)
    distinct=set(map(tuple,a));arank=len(pivots(a%P,P)[0])
    z=dict(input_sha256={str(p.name):v for p,v in hc.PINS.items()},tested_prime=P,total_scalar_weight_zero_monomials=284,raising_rank=269,
           unisolvent_jet_indices=sel,scalar_jets=f,symmetric_local_binary_rank_mod_prime=arank,
           distinct_rows=len(distinct),nonzero_source_samples=int(np.count_nonzero(y)),combined_rank_mod_prime=len(cols),
           independent_columns=cols,numerators=list(map(str,w)),denominator=str(den),verified_exact_rows=len(T),
           certificate='On all 225 specialized jet pairs and the 42 auxiliary comparison rows the final source80 column of system() equals the displayed combination of preceding columns.')
    if save:(hc.HERE/'clebsch-two-plane-obstruction.json').write_text(json.dumps(z,indent=2)+'\n',encoding='utf-8')
    print('all symmetric 2+2 jet backgrounds: scalar dimensions',284,269,15,'rank',arank,'combined',len(cols),'exact checks',len(T),'nonzero source samples',np.count_nonzero(y),'nonzero witness entries',sum(bool(v) for v in w),'denominator digits',len(str(den)),flush=True)
if __name__=='__main__':run('--save' in sys.argv)

