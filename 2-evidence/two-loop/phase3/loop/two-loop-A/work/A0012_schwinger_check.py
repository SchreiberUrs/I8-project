"""Independent source-dependent strict-Schwinger checks and Route-U calibration."""
import A0012_schwinger as S
from A0004_tensor import radial,moments
from A0004_vacuum import half_gamma
from physical_gravitino_cut import G,SIG,EYE
from fractions import Fraction as Q
from math import factorial,prod
from itertools import combinations,permutations
from pathlib import Path
from hashlib import sha256
import json,numpy as np
W=Path(__file__).resolve().parent
def controls():
    if any((p/q).exists() for p in (W.parent,W.parent.parent) for q in ('STOP','PAUSE')):raise SystemExit('Control file present')
def bubble_twice(d,abc):
    """Residue from two successive massless momentum convolutions at nonzero p."""
    n=d-sum(abc);h=(d-1)//2
    assert d%2 and n>=0
    return ((-1)**n*prod(half_gamma(h-a) for a in abc)/
            (2*factorial(n)*prod(factorial(a-1) for a in abc)*half_gamma(3*h+1-sum(abc))))
def fixture(which):
    def expand(word):
        if word.family!=which:return ()
        # In these two distinct doublet theories only T=-c or R_yy=-2c survives.
        abc=tuple(path.count('G') for path in word.paths)
        c=-1 if which=='split' else -2
        n=12-sum(abc)
        # F=A B C p^2. Each proper-time numerator shifts the gamma normalization.
        w=Q((-1)**n,factorial(n))*prod(S.rising(a,n) for a in abc)
        return [('source',c*w,tuple(a+n for a in abc),0,0,n)]
    strict=S.ward_coefficient(expand)['source',(0,0,0)]
    if which=='endpoint':
        # Direct strict versus continued kinetic contraction: +eps Omega on
        # each line. The d-dimensional cancellation leaves two scaleless loops.
        separate=-2*bubble_twice(13,(1,2,1))
    else:
        # A constant background rescales the three Schwinger path lengths;
        # U is quadratic. Vary the complete ordinary theta, including -1/12.
        separate=Q(1,3)*bubble_twice(11,(1,1,1))
    assert strict==separate
    return str(strict)
def marks():
    count={};tensor_count=0
    for d in range(3,70,2):
        controls();n=0
        for a in range(1,d):
            for b in range(1,d+1-a):
                powers=(a,b,d+1-a-b);p=0
                cofactor=Q(0)
                for j in (1,2):
                    v=list(powers);v[j]+=1;cofactor+=powers[j]*radial(d+2,*v)
                assert cofactor==S.mark_scalar(d,powers,p)
                n+=1
        count[str(d)]=n
    for degree in range(0,13,2):
        r=degree//2
        for m in range(degree+1):
            n=degree-m;abc=(3+r,4,4)
            assert S.moment(abc,m,n)==moments(*abc,m,n)
            # Verify marking at all three path positions against a genuinely
            # different contraction: insert each expanded adjugate monomial
            # into the original dimension-shift residue before doing the sum.
            for path in range(3):
                aa=tuple(v+int(j==path) for j,v in enumerate(abc));b={}
                for mon,cof,weight in S.wick_powers(m,n):
                    x=tuple(a+c for a,c in zip(aa,cof));w=weight*prod(S.rising(a,c) for a,c in zip(aa,cof))
                    for j,v in enumerate(x):
                        if j==path:continue
                        q=list(x);q[j]+=1;b[mon]=b.get(mon,0)+w*v*radial(13+degree,*q)
                assert S.moment(aa,m,n,path)=={k:v for k,v in b.items() if v}
                tensor_count+=1
    return count,tensor_count
def source_form():
    # Test the actual epsilon-times-gravitino BV source on the transverse
    # three-form kinetic block. Strip the action's common bilinear prefactor.
    B=EYE
    for i in range(5,10):B=B@G[i]
    eps=np.array([(7*k+3)%17-8 for k in range(32)],np.int64)
    psi=np.array([[(3*k+5*j+j*k+2)%13-6 for k in range(32)] for j in range(11)],np.int64)
    e=eps@B;probe={v:((v[0]+2)*(v[1]+3)+7*v[2])%11-5 for v in combinations(range(10),3)}
    three=Q(0);literal=Q(0)
    for (a,b,c),w in probe.items():
        val=sum(int(e@G[i]@G[j]@psi[k]) for i,j,k in ((a,b,c),(b,c,a),(c,a,b)))
        three+=Q(w*val,3)
        for per in permutations((a,b,c)):
            i,j,k=per;sg=(-1)**sum(x>y for p,x in enumerate(per) for y in per[p+1:])
            literal+=Q(w*sg*int(e@((G[i]@G[j]-G[j]@G[i])@psi[k])),12)
    assert three==literal and three
    # p points along axis 10. The 120 selected A modes are all transverse.
    z=Q(7,5);p2=9;direct=Q(p2,p2+z)*literal
    assert direct==three-z*three/(p2+z)
    # A nonzero weighted strict loop residue accompanies the open source.
    weighted=three*S.mark_scalar(11,(4,4,4),0)
    independent=three*8*radial(13,4,4,5)
    assert weighted==independent==three/124740
    return dict(open_source=str(three),kinetic_cancellation=str(direct),regulator_remainder=str(-z*three/(p2+z)),
                marked_logarithmic_source_over_pi=str(weighted),polarization_components=len(probe))
def main():
    controls();counts,tensors=marks();line=fixture('split');end=fixture('endpoint')
    assert (line,end)==('1/826081027200','1/11978174894400')
    f=W/'A0012-gaussian-boxes.json';boxes=json.loads(f.read_bytes().decode('utf-8-sig'))
    assert boxes['primitive_integer_coefficients']==[438,-53] and Q(boxes['normalization'])==Q(1,48*5791500)
    inp=[Path(__file__),W/'A0012_schwinger.py',W/'A0012_gaussian_boxes.py',f,W/'A0004_tensor.py',W/'A0004_vacuum.py',W/'physical_gravitino_cut.py',W/'A0005-certificate.json']
    return dict(ordinary_box=[438,-53,boxes['normalization']],ordered_scalar_checks=sum(counts.values()),ordered_at_D11=counts['11'],
        marked_polarized_checks=tensors,contractible_source_over_pi=dict(split=line,endpoint=end),actual_CJS_source_block=source_form(),
        theta_words=[dict(path=w.path,family=w.family,left=w.left,paths=w.paths,right=w.right,coefficient=str(w.coefficient)) for w in S.theta_words()],
        inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in inp})
if __name__=='__main__':print(json.dumps(main(),indent=1))

