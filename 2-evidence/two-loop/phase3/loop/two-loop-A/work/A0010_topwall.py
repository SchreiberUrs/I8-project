"""Exact leading GX wall on the (3,3,3,0) pure-gravity tester, including
the physical five-wave function. Extract both spectator constants on the
actual triple root. Raw five-dimensional incidence is fixed independently."""
from A0010_wallshift import pairframe,FLAGS,XI,qcoef,br,interp,F,controls
from A0010_gxwall import T
from A0010_trace import weight
from math import comb,prod
from pathlib import Path
import json
def pure(h,j,fi,x):
    side=(h,3,3+j);other=[a for a in range(1,4) if a!=j]
    sc=[1]*4;sc[other[0]]=x
    l,r=pairframe(side,XI,FLAGS[fi],sc,j)
    # After the diagonal spacetime rescaling diag(1,1/rho), compensate
    # the soft legs by their little group. The five-wave D function stays
    # of weight zero: eight powers of masses cancel two cyclic denominators.
    labels=[7,*r[0]];u=[];v=[]
    for i,L,D in zip(labels,r[1],r[2]):
        soft=3<=i<7
        u.append((0,qcoef(L[1],0)) if soft else (qcoef(L[0],0),qcoef(L[1],1)))
        v.append(tuple(qcoef(a,int(soft)) for a in D))
    assert all(sum(a[i]*b[k] for a,b in zip(u,v))==0 for i in (0,1) for k in (0,1))
    # Fuse a pure 4-point graviton. Its anti-MHV bracket to the eighth
    # power times the quartic body equals one angle and one square to the fourth.
    low_positive={0,1,3};occ=[int(i not in low_positive) for i in side]
    q=2-sum(occ);occ.append(q)
    I=[i for i,b in enumerate(occ) if b];H=[i for i,b in enumerate(occ) if not b]
    a=qcoef(br(l[1][I[0]],l[1][I[1]]),0)
    sq=br(l[2][H[0]],l[2][H[1]]);assert qcoef(sq,0)==0
    sq=qcoef(sq,1)
    rr=[1-q]+[int(i not in low_positive) for i in r[0]];K=[i for i,b in enumerate(rr) if not b]
    b0=qcoef(br(r[2][K[0]],r[2][K[1]]),0)
    c=br(FLAGS[fi][0],((1,0),(0,1),(-1,-1))[h])
    assert (a*sq)**4*b0**8==c**4
    return T.m.f5(v,u,2)*(a*sq)**4*b0**8
def run():
    controls();path=Path(__file__).parent
    orient=json.loads((path/'A0010-fourfive.json').read_bytes())
    assert all(v['raw_middle_over_stripped']==v['raw_extreme_over_stripped']=='1' for v in orient)
    calibrations=[json.loads(p.read_bytes()) for p in path.glob('A0010-contourcheck*.json')]
    assert len(calibrations)>=2
    assert all(v['observed']==[(-x)%65537 for x in v['expected_mod']] and any(v['observed']) for v in calibrations)
    assert -3*weight(3)*comb(8,3)==-1
    results=[]
    # On the stripped wall e.g. s_low^4 times this degree-zero five-body
    # Laurent polynomial has x-exponents from -4 to +4 (two cyclic
    # denominators and a degree-eight homogeneous mass numerator).
    # Use one determining grid for each inequivalent hard and marked label.
    for fi in range(2):
        right=FLAGS[fi];hard=((1,0),(0,1),(-1,-1));cs=[br(right[0],h) for h in hard]
        sums=[]
        for h in range(3):
            for j in range(1,4):
                controls();xs=list(range(1,10));ys=[F(x)**4*pure(h,j,fi,x) for x in xs]
                coeff=[interp(xs,ys,k) for k in range(9)]
                assert sum(v*F(10)**k for k,v in enumerate(coeff))==F(10)**4*pure(h,j,fi,10)
                assert coeff[4]==4*cs[h]**4
                # Common low-first has zero contribution in the chosen
                # s_low^4 numerator extension. Marked-first divides by
                # c_low*s_low. The signed high row is minus the pure low.
                sums.append(coeff[4]/cs[h])
        p=prod(cs);normalized=sum(sums)/p;assert normalized==36
        results.append(dict(flag=fi,hard_factor=str(p),nine_stripped=list(map(str,sums)),
             normalized_stripped=str(normalized),normalized_oriented_mod_65537=(-int(normalized))%65537))
    return results
if __name__=='__main__':print(json.dumps(run(),indent=2))

