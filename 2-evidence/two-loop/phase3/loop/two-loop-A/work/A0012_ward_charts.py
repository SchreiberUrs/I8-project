"""Six-charge Ward adjoints on all ten-wave daughter charts, and the ten residual charges.

Charge parameters of degrees 5,4 pair with degrees 1,2 by the flat CJS
supersymmetry bilinear. The residual charge on the top eight-state space is
the archived vector/form map. No all-orders or generic-fibre gluing is used.
"""
import gzip
import hashlib
import json
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import combinations
import runpy
import numpy as np
from A0012_nine_plane import TRACK,PUBLIC,add,scale,hdata,qmatrix
from flint import fmpq_mat

PAIRS=list(combinations(range(5),2))
CAND=list(range(15))
def sgn(seq):return (-1)**sum(x>y for i,x in enumerate(seq) for y in seq[i+1:])
def covectors(h,j):
    # Rows Omega, i_e0 Omega,...,i_e4 Omega; columns f_a, f_a wedge f_b.
    if j<5:return [h[j]]+[0]*5
    a,b=PAIRS[j-5]
    return [0]+[(-h[a] if k==b else h[b] if k==a else 0) for k in range(5)]
def residual(h,i,j):
    ab=PAIRS[i];cd=PAIRS[j]
    if set(ab)&set(cd):return 0
    k=10-sum(ab+cd)
    return h[k]*sgn((k,)+ab+cd)
def neg_matrix(hard,slots):
    return qmatrix([covectors(hard[i],j) for i in slots for j in CAND]).transpose()
def biv_matrix(hard,slots):
    return qmatrix([[-residual(hard[i],k,j) for i in slots for j in range(10)] for k in range(10)])
def select_columns(m):
    r,n=m.rref()
    return [next(j for j in range(m.ncols()) if r[i,j]) for i in range(n)]
def basis(M,slots,width):
    selected=select_columns(M)
    g=fmpq_mat([[M[i,j] for j in selected] for i in range(M.nrows())])
    if g.ncols()!=g.nrows():return None
    inv=g.inv()
    assert inv*g==fmpq_mat([[int(i==j) for i in range(g.nrows())] for j in range(g.ncols())])
    labels=[(slots[j//width],j%width) for j in selected]
    # Each transformed diagonal N'_i pairs to one single-leg hard charge.
    return dict(positive=labels,lower_basis=[[str(inv[i,j]) for j in range(inv.ncols())] for i in range(inv.nrows())],
                determinant=str(g.det()))
def one_leg(h):
    ops=np.zeros((10,15,15),dtype=np.int64)
    for k,(a,b) in enumerate(PAIRS):
        for x in range(5):
            v=[0]*5;v[a]=-int(x==b);v[b]=int(x==a)
            ops[k,5:,x]=[-(h[i]*v[j]-h[j]*v[i]) for i,j in PAIRS]
        for j,(c,d) in enumerate(PAIRS):
            if len({a,b,c,d})==4:
                e=10-a-b-c-d;ops[k,e,5+j]=sgn((a,b,c,d,e))
    pivot=next(i for i,x in enumerate(h) if x)
    screen=[]
    for i in range(5):
        if i==pivot:continue
        v=[0]*15;v[i]=h[pivot];v[pivot]=-h[i];screen.append(v)
        screen.append([0]*5+[h[a]*int(b==i)-h[b]*int(a==i) for a,b in PAIRS])
    screen=np.array(screen,dtype=np.int64).T
    assert qmatrix(screen.tolist()).rank()==8
    for i in range(10):
        for j in range(i,10):
            assert np.array_equal((ops[i]@ops[j]+ops[j]@ops[i])@screen,residual(h,i,j)*screen)
    return 55*8
def car_check(n):
    # Matrix-free exterior representation with arbitrary non-isotropic choices
    # of positive dual. The correction can use one hard operator per dual.
    N=1<<n
    def action(v,i,create):
        w=[0]*N
        for mask,x in enumerate(v):
            if bool(mask&(1<<i))==create:continue
            w[mask^(1<<i)]=x*(-1)**((mask% (1<<i)).bit_count())
        return w
    def neg(v,i):return action(v,i,True)
    def pos(v,i):
        a=action(v,i,False);b=neg(v,(i+1)%n)
        return [x+3*y for x,y in zip(a,b)]
    def proj(v,i):return neg(pos(v,i),i)
    def prefix(v,k):
        for i in reversed(range(k)):v=proj(v,i)
        return v
    v=[(i*i%47)-23 for i in range(N)]
    terminal=prefix(v,n);y=terminal.copy()
    for i in range(n):
        term=prefix(pos(neg(v,i),i),i)
        y=[a+b for a,b in zip(y,term)]
    assert v==y and all(not any(neg(terminal,i)) for i in range(n))
    assert prefix(terminal,n)==terminal
    return N
def physical_check():
    # Gate A2 uses normalized q=r Q, r^2=-2, and the top *wave* rather
    # than its suspended tester. Its scalar translation is -B(eps,gamma(h)eta)/2.
    gate=PUBLIC.parents[3]/'2-evidence/two-loop/gateA/A2-clifford-lab.py'
    g=runpy.run_path(str(gate))
    neg=[{31:1}]+[g['eps_contract'](i) for i in range(5)]
    pos=[{1<<i:1} for i in range(5)]+[{(1<<i)|(1<<j):1} for i,j in PAIRS]
    zero=[g['eps_biv'](i,j) for i,j in PAIRS]
    value=lambda eps,k,eta:-Q(g['bil'](eps,g['gamma'](k,eta)),2)
    for k in range(5):
        h=[int(i==k) for i in range(5)]
        for j,eta in enumerate(pos):
            assert [value(e,k,eta) for e in neg]==covectors(h,j)
        for i,e in enumerate(zero):
            assert [value(e,k,t) for t in zero]==[-residual(h,i,j) for j in range(10)]
    # Direct action checks on the propagating, three-form wave. Removing the
    # free gauge difference by wedging with p uses physical curvature only.
    q=g['charge'];ss=g['state_sum'];vac=(0,({}, {14:1}));p={0:1}
    for e,t in [(neg[0],pos[0]),(neg[2],pos[5]),(neg[2],pos[6]),(zero[4],zero[9])]:
        s=ss((-2,q(p,e,q(p,t,vac))),(-2,q(p,t,q(p,e,vac))))
        c=s[1][1];v=value(e,0,t)
        assert g['formwed_vec'](p,c)==g['formwed_vec'](p,{14:v})
    return dict(physical_negative_and_positive=5*6*15,physical_residual=5*100,
                direct_CJS_state_compositions=4,
                convention='physical waves: minus B(eps,gamma(h)eta)/2; suspended archived bivector testers: opposite scalar')
def main():
    bridge=physical_check()
    h0,velocity,cuts=hdata()
    h=[add(a,b) for a,b in zip(h0,velocity)]
    @cache
    def neg(pair):
        return basis(neg_matrix(h,pair),pair,15)
    @cache
    def biv(triple):
        return basis(biv_matrix(h,triple),triple,10)
    charts={};counts=Counter();nrefs=Counter();brefs=Counter()
    high={}
    for cut in cuts:
        for ids in (tuple(cut),tuple(i for i in range(10) if i not in cut)):
            m=len(ids)+1
            pair=next(p for p in combinations(ids,2) if neg(p))
            nrefs[pair]+=1
            # Only stripped nine-leg tops require the ten bivector equations.
            triple=None
            if m==9:
                triple=next(p for p in combinations(ids,3) if biv(p))
                brefs[triple]+=1
            charts[','.join(map(str,ids))]=(pair,triple)
            weights=range(3*m-7-int(m%2==0)+2,3*m+1,2)
            # The first charge lowers by two, the next five lower by one.
            high[m]=[(w,max(1,3*m-w)) for w in weights]
            assert all(sum([2,1,1,1,1,1][:k])>3*m-w for w,k in high[m])
            counts[m]+=1
    assert len(charts)==1002 and counts[9]==45
    # Residual bilinear and signs checked directly on each conserved top screen.
    screen_tests=sum(one_leg(t) for t in h)
    # Check the summation with a non-isotropic single-leg dual implementation;
    # no extra 10-by-10 diagonal-only subtraction is necessary.
    exterior=[car_check(n) for n in (6,10)]
    payload=dict(negative={','.join(map(str,k)):neg(k) for k in nrefs},
                 bivector={','.join(map(str,k)):biv(k) for k in brefs},daughter_charts=charts)
    data=json.dumps(payload,separators=(',',':')).encode()
    (TRACK/'work/A0012-ward-chart-coefficients.json.gz').write_bytes(gzip.compress(data,mtime=0))
    print(json.dumps(dict(ordered_daughters=len(charts),daughter_arities=dict(sorted(counts.items())),
       negative_hard_pair_charts=len(nrefs),bivector_hard_triple_charts=len(brefs),
       forbidden_weight_and_needed_charge_count=high,exact_bivector_clifford_columns=screen_tests,
       checked_exterior_module_dimensions=exterior,upper_weights_sha256=hashlib.sha256(data).hexdigest(),physical_charge_calibration=bridge,
       interpretation="pointwise high-weight component is the explicit signed sum of negative Ward observables. The residual projection supplies pointwise jointness only."),indent=2))
if __name__=="__main__":main()

