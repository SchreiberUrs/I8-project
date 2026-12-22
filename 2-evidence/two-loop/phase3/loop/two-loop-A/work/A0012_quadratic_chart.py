"""Numerical rational pivot certificate for the first full homogeneous
ambient action block. Weight-20 quadratic actions split 5 H, 2 C, 4 psi.
The one-local-ghost stationary gauge readings have rank four.
"""
from A0012_short_pair_weights import G,TRACK,unit
from A0012_boson_response import dual,dualmask,exterior,lower,inner
from A0012_actual_fp_period import vec
from random import Random
from flint import fmpq_mat
from fractions import Fraction as F
from math import prod
import json
def d(a,b):return sum(t*b[dual(i)] for i,t in enumerate(a))
def hs(p,x):return [[p[i]*x[j]+p[j]*x[i] for j in range(11)] for i in range(11)]
def hpair(p,x,y):
    r=d(p,p);a=sum(x[i][dual(i)] for i in range(11));b=sum(y[i][dual(i)] for i in range(11))
    v=[sum(row[i]*p[dual(i)] for i in range(11)) for row in x];w=[sum(row[i]*p[dual(i)] for i in range(11)) for row in y]
    x0=d(v,p);y0=d(w,p)
    return [r**10*sum(x[i][j]*y[dual(i)][dual(j)] for i in range(11) for j in range(11)),r**10*a*b,
        r**9*d(v,w),r**9*(a*y0+b*x0),r**8*x0*y0]
def contraction(p,A):
    z={}
    for i,t in enumerate(p):
        if not t:continue
        for m,w in G['formcontract'](A,dual(i)).items():z[m]=z.get(m,0)+t*w
    return z
def cp(p,a,b):
    r=d(p,p)
    return [r**10*inner(a,lower(b)),r**9*inner(contraction(p,a),lower(contraction(p,b)))]
def addsp(terms):
    y={}
    for a,t in terms:
        for k,v in t.items():y[k]=y.get(k,0)+a*v
    return {k:v for k,v in y.items() if v}
def sp(p,a,b):
    r=d(p,p)
    def sl(x):return G['slash'](vec(p),x)
    def gm(x):return addsp((1,G['gamma'](i,w)) for i,w in enumerate(x))
    def mom(x):return addsp((p[dual(i)],w) for i,w in enumerate(x))
    bil=G['bil'];ga,gb=gm(a),gm(b);ma,mb=mom(a),mom(b)
    return [r**9*sum(bil(w,sl(b[dual(i)])) for i,w in enumerate(a)),
       r**9*bil(ga,sl(gb)),r**8*bil(ma,sl(mb)),r**9*(bil(ga,mb)+bil(gb,ma))]
def pad(tag,x):return [0]*{'H':0,'C':5,'S':7}[tag]+x+[0]*{'H':6,'C':4,'S':0}[tag]
def main():
    rnd=Random(98172);rows=[];hold=[];basis=[]
    ri=lambda:rnd.randint(-2,2)
    def spin():return {j:ri() for j in rnd.sample(range(32),9)}
    def fm(k):return {sum(1<<i for i in rnd.sample(range(11),k)):ri() for _ in range(11)}
    def h():
        m=[[ri() for i in range(11)] for j in range(11)]
        return [[m[min(i,j)][max(i,j)] for j in range(11)] for i in range(11)]
    def test(p,raw):
        a=[ri() for _ in range(11)];b=[ri() for _ in range(11)];u,v=spin(),spin()
        sa=lambda k:[{j:x*w for j,w in k.items()} for x in p]
        H=hpair(p,h(),h()) if raw else hpair(p,hs(p,a),hs(p,b))
        C=cp(p,fm(3),fm(3)) if raw else cp(p,exterior(vec(p),fm(2)),exterior(vec(p),fm(2)))
        S=sp(p,[spin() for i in p],[spin() for i in p]) if raw else sp(p,sa(u),sa(v))
        return [pad(k,z) for k,z in zip('HCS',(H,C,S))]
    for j in range(15):
        v=tuple(ri() for _ in range(5));p=tuple(ri() for _ in range(4))+(sum(a*b for a,b in zip((1,2,3,5,1),v)),)+v+(0,)
        if not d(p,p):continue
        basis.extend(test(p,True));hold.extend(test(p,False))
    assert fmpq_mat(basis).rank()==11 and fmpq_mat(hold).rank()==4
    for z in hold:
        if fmpq_mat(rows+[z]).rank()>len(rows):rows.append(z)
    M=fmpq_mat(rows);R,r=M.rref();J=[next(j for j,x in enumerate(k) if x) for k in R.tolist()[:r]]
    minor=fmpq_mat([[z[j] for j in J] for z in rows]);H=fmpq_mat(hold)
    coeff=fmpq_mat([[z[j] for j in J] for z in hold])*minor.inv()
    assert coeff*M==H
    print(json.dumps(dict(raw_action_dimension=11,local_chart_rank=r,selected_rows=rows,pivot_action_columns=J,
        determinant=str(minor.det()),stationary_holdouts=len(hold),all_reconstructed_entries=H.nrows()*H.ncols(),
        measure='actual free Ward variation between two pure gauge waves on H9; a null physical leg vanishes by the positive powers of p² in this homogeneous two-field block. Random generic gauge labels and unconstrained field independence checks use the fixed seed.'),indent=2))
if __name__=='__main__':main()
