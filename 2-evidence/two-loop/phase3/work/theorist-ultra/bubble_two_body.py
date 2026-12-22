"""Strict weighted bubble from compact two-body moments, including a signed CJS calibration."""
from fractions import Fraction as F
from functools import cache
from math import prod,comb,factorial
from itertools import product
from pathlib import Path
import hashlib,json,sys

HERE=Path(__file__).resolve().parent
TRACK=HERE.parents[1]/'loop'/'two-loop-B'/'work'

@cache
def gamma_half(n):
    """Gamma(1/2+n)/sqrt(pi)."""
    if n==0:return F(1)
    if n>0:return F(2*n-1,2)*gamma_half(n-1)
    return gamma_half(n+1)/F(2*n+1,2)

def odd_df(a):
    return prod(range(1,2*a,2))

def weight(a):
    return 2*sum((F(1,2*h+1) for h in range(a)),F())

def cut(j,axes):
    r=sum(axes)
    return F((-1)**r*prod(odd_df(a) for a in axes),
             2**(j+2*r)*prod(10+2*i for i in range(r)))

def schwinger(j,axes):
    r=sum(axes)
    acc=F()
    for h in range(j//2+1):
        a=4+r+j-h;b=4+r+h
        gauss=F(comb(j,2*h)*odd_df(h)*prod(odd_df(i) for i in axes),2**(r+h))
        acc+=gauss*gamma_half(-4-r-h)*gamma_half(a)*gamma_half(b)/factorial(a+b)
    return acc*6144

def moments():
    cases=weighted=0
    for j in range(11):
        for a in product(range(5),repeat=3):
            if j+2*sum(a)>12:continue
            cc=cut(j,a);sc=schwinger(j,a)
            assert sc==cc,(j,a,sc,cc)
            # A differentiated Gaussian/Mellin in each test axis before the scale integral.
            # Its common scale and digamma terms cancel between the two logarithms.
            e1=2*sum((F(1,2*t+1) for t in range(a[0])),F())
            e2=2*sum((F(1,2*t+1) for t in range(a[1])),F())
            assert sc*(e1-e2)==cc*(weight(a[0])-weight(a[1]))
            cases+=1;weighted+=bool(e1-e2)
    return dict(tensor_monomials=cases,nonzero_directional_differences=weighted)

def physical():
    ref=json.loads((TRACK/'B21-signed-short-path.json').read_bytes())
    long=json.loads((TRACK/'B21-path-integral.json').read_bytes())
    # Independently take the two remaining outer angular functionals from the CS-only calibration.
    frames=[[F(),F()] for _ in range(2)]
    for row in long['terms']:
        j=row['spin_order'];val=F(row['signed_contribution_over_pi'])
        if row['part']=='outer':frames[j][0]+=val/F(-140)
        if row['part']=='short':frames[j][1]+=val/F(20)
        if row['part']=='isotropic':assert val==0
    total=F();sum_mean=F();sum_axis=F();checks=[]
    for (name,co),expected in zip(ref['short_kernel_coefficients'],ref['physical_and_ghost_parts']):
        a,b,c,d,g=map(F,co)
        scalar=(-a+b)/4+c/2+d-3*g/40
        anis=-g/20
        w=F(expected['statistical_and_relative_action_weight'])
        # Express measured outer functionals in the short covariance units B/(-40).
        s=-40*scalar;t=-20*anis
        assert s==F(expected['unweighted_outer_scalar_per_covariance'])
        assert t==F(expected['unweighted_axis_anisotropy'])
        vals=[w*(s*L+t*M) for L,M in frames]
        assert vals==list(map(F,expected['signed_ordered_single_path_over_pi']))
        total+=6*sum(vals);sum_mean+=w*scalar;sum_axis+=w*anis
        checks.append([name,str(scalar),str(anis)])
    assert sum_mean==F(32,3) and sum_axis==0
    assert total==F(ref['labelled_sum_over_pi'])
    return dict(per_species_mean_and_axis=checks,signed_mean=str(sum_mean),signed_anisotropy=str(sum_axis),
                ten_spin_order_comparisons=True,twelve_labelled_placements_over_pi=str(total))

def run():
    assert gamma_half(-4)*gamma_half(4)**2/factorial(8)==F(1,6144)
    # Residue at zero of Memo 100's sigma-family, divided by four and pi.
    scalar=gamma_half(4)**3/(2*factorial(8)*gamma_half(13))
    assert scalar==F(1,275360342400)
    receipt=dict(bubble_over_pi_to_three_halves='1/6144',simple_yukawa_log_over_pi=str(scalar),
                 independent_schwinger=moments(),CJS=physical(),inputs={
                     p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in
                     (Path(__file__),TRACK/'B21-signed-short-path.json',TRACK/'B21-path-integral.json')})
    print(json.dumps(receipt,indent=2))
    if '--save' in sys.argv:(HERE/'bubble-two-body.json').write_text(json.dumps(receipt,indent=2)+'\n',encoding='ascii')
if __name__=='__main__':run()
