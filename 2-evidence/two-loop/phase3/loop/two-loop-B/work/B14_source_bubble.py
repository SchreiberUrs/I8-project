"""A sourced graviton block of the marked 10D effective action. All loop moments are analytic."""
from fractions import Fraction as Q
from itertools import product
from math import comb, factorial, prod
from time import process_time
import numpy as np

# The tensor is supported in time plus five spatial directions. Index 6 is a representative
# of the D-6 equal orthogonal indices summed by the covariant graviton numerator.
N = 7
metric = np.array([-1, 1, 1, 1, 1, 1, 1], dtype=np.int64)
unit = np.eye(N, dtype=np.int64)
p = unit[0] + unit[1]
q = unit[0] - unit[1]
a = 4
active_spatial = 4


def strength(v, e):
    return (np.outer(v, e) - np.outer(e, v)) * metric


def tr(m):
    return int(np.trace(m))


def t8(a1, a2, a3, a4):
    ab, ac, ad = a1@a2, a1@a3, a1@a4
    cd, bd, bc = a3@a4, a2@a4, a2@a3
    return (8*(tr(ab@cd) + tr(ac@bd) + tr(ac@a4@a2))
            - 2*(tr(ab)*tr(cd) + tr(ac)*tr(bd) + tr(ad)*tr(bc)))


def source_terms(z, *, direct=False, source="same"):
    """Coefficient before the physical profile and the -1/2 trace-log cross factor."""
    assert len(z) == 5
    k = -unit[0] + sum(int(v)*unit[j+1] for j, v in enumerate(z))
    ell = -2*unit[0] - k
    kforms = [strength(k, e) for e in unit]
    lforms = [strength(ell, e) for e in unit]
    # On the cut, s=4, t,u=-2(1 +/- n_1). This polynomial extension also specifies interpolation.
    s2 = 24 + 8*int(z[0])**2
    coeffs = [0]*N
    for b, c in product((2, 3), repeat=2):
        # Both external h are transverse, traceless diag(0,0,1,-1,...).
        ext_sign = 1 if b == c else -1
        f1, f2 = strength(p, unit[b]), strength(q, unit[c])
        if direct:
            T = np.array([[t8(f1, f2, x, y) for y in lforms] for x in kforms],dtype=np.int64)
            for i in range(N):
                if i == a:
                    continue
                # Twice the de Donder polarization from a single off-diagonal matrix entry.
                E = np.outer(unit[a],unit[i]) + np.outer(unit[i],unit[a])
                sew = int(np.einsum('ij,rs,ir,js->', T, T, E, E, dtype=np.int64))
                assert sew % 2 == 0
                coeffs[i] += ext_sign * int(metric[i]) * (sew//2) * s2
        else:
            aa = t8(f1, f2, kforms[a], lforms[a])
            for i in range(N):
                if i == a:
                    continue
                mixed = (aa*t8(f1, f2, kforms[i], lforms[i])
                         + t8(f1, f2, kforms[a], lforms[i])*t8(f1, f2, kforms[i], lforms[a]))
                coeffs[i] += ext_sign * int(metric[i]) * mixed * s2
    # The source Hessian contributes 2/3, the internal two symmetrizations contribute 1/2.
    if source == "physical_euler":
        return -Q(coeffs[2],3), Q(0)
    if source == "complement_sum":
        return -Q(coeffs[5],3), -Q(coeffs[6],3)
    assert source == "same"
    return Q(sum(coeffs[:6]), 3), Q(coeffs[6], 3)


def indices(d, degree):
    if d == 0:
        yield ()
        return
    for k in range(degree+1):
        yield from ((k, *tail) for tail in indices(d-1, degree-k))


def newton(a):
    co = [1]
    for j in range(a):
        nxt = [0]*(len(co)+1)
        for k, v in enumerate(co):
            nxt[k] -= j*j*v
            nxt[k+1] += v
        co = nxt
    return co


def interpolate(values):
    # Tensor divided differences at the lower-closed set sum(a)<=3 with nodes z_j^2.
    result = {}
    for a in sorted(values, key=sum):
        limits = [range(k+1) for k in a]
        pieces = [Q(v) for v in values[a]]
        for b in product(*limits):
            if b == a:
                continue
            mult = prod(a[j]**2-u*u for j, k in enumerate(b) for u in range(k))
            for side in range(2):
                pieces[side] -= result[b][side]*mult
        den = prod(k*k-u*u for k in a for u in range(k))
        result[a] = [v/den for v in pieces]
    monomials = {}
    for a, coeff in result.items():
        basis = [newton(k) for k in a]
        for power in product(*(range(k+1) for k in a)):
            scale = prod(s[k] for s,k in zip(basis,power))
            out = monomials.setdefault(power,[Q(0),Q(0)])
            for side in range(2):
                out[side] += scale*coeff[side]
    return {k:v for k,v in monomials.items() if any(v)}


def moment_and_derivative(powers, D):
    """Uniform sphere in d=D-1 space, grouping the last d-4 coordinates; derivative w.r.t. D."""
    n = sum(powers)
    residual = D-5
    numerator = prod(1+2*j for k in powers[:4] for j in range(k))
    numerator *= prod(residual+2*j for j in range(powers[-1]))
    denominator = prod(D-1+2*j for j in range(n))
    m = Q(numerator,denominator)
    log_der = sum((Q(1,residual+2*j) for j in range(powers[-1])),Q(0))
    log_der -= sum((Q(1,D-1+2*j) for j in range(n)),Q(0))
    return m,m*log_der


def mean(coeff,D):
    f,d = Q(0),Q(0)
    for powers,(base,tail) in coeff.items():
        m,mp = moment_and_derivative(powers,D)
        val = base+(D-6)*tail
        f += m*val
        d += mp*val+m*tail
    return f,d


def trace_chart_check():
    # With lower metric variation h, the Lorentz-mixed H has H^t eta=eta H.
    H = np.arange(N*N,dtype=np.int64).reshape(N,N)%5-2
    K = np.arange(N*N,dtype=np.int64).reshape(N,N)%7-3
    H0, K0 = H+H.T, K+K.T
    H, K = metric[:,None]*H0, metric[:,None]*K0
    A = np.outer(unit[a],unit[a])
    def comm(X,Y):
        return X@Y-Y@X
    from_log = Q(tr(A@(comm(H,comm(K,A))+comm(K,comm(H,A)))),6)
    functional = Q(2,3)*sum(int(metric[i]*H0[a,i]*K0[a,i]) for i in range(N) if i!=a)
    assert from_log == functional and functional
    # Check the same mixed BCH coefficient directly in log((1+tA)e^h(1+tA))
    # by products of polynomial matrices, extracting the coefficient of t*u*v.
    keys = list(product(range(2),repeat=3))
    def mp(X,Y):
        ans = {}
        for k1,v1 in X.items():
            for k2,v2 in Y.items():
                j = tuple(x+y for x,y in zip(k1,k2))
                if max(j)<=1:
                    ans[j] = ans.get(j,0)+v1@v2
        return ans
    I = np.eye(N,dtype=object)
    AH = {(0,0,0):I,(1,0,0):A.astype(object)}
    expH = {(0,0,0):I,(0,1,0):H.astype(object),(0,0,1):K.astype(object),
            (0,1,1):(H.astype(object)@K+K.astype(object)@H)*Q(1,2)}
    X = mp(mp(AH,expH),AH)
    del X[0,0,0]
    X2 = mp(X,X)
    X3 = mp(X2,X)
    raw = X[1,1,1]-X2[1,1,1]*Q(1,2)+X3[1,1,1]*Q(1,3)
    assert raw[a,a] == from_log
    return str(functional)


def certificate():
    start = process_time()
    chart_check = trace_chart_check()
    nodes = list(indices(5,3))
    assert len(nodes)==56
    values = {a:source_terms(a) for a in nodes}
    pol = interpolate(values)
    for z in ((1,2,1,0,-1),(-1,0,0,1,0),(2,-1,-2,1,1),(0,1,0,-1,2)):
        val = source_terms(z)
        check = [sum(co[i]*prod(x**(2*j) for x,j in zip(z,pow)) for pow,co in pol.items())
                 for i in range(2)]
        assert tuple(check)==val and source_terms(z,direct=True)==val
    central = (Q(3,5),Q(4,5),Q(0),Q(0),Q(0))
    point = sum((v[0]+4*v[1])*prod(x**(2*j) for x,j in zip(central,k)) for k,v in pol.items())
    N10, dN = mean(pol,10)
    # Residue of the scalar bubble in units (4*pi)^-5, for s=4, measure d^D k/(2*pi)^D.
    bubble_pole = Q(4**3,840)
    log_cross = Q(-1,2)
    basic_pole = log_cross*N10*bubble_pole
    eps_finite = log_cross*(-2*dN)*bubble_pole
    harm = lambda n: sum((Q(1,j) for j in range(1,n+1)),Q(0))
    scalar_finite = 2*harm(7)-harm(3)
    assert all((point,N10,dN,basic_pole,eps_finite))
    # At zero explicit soft legs the normalized W has f(0)=0. Pullback supplies f'(0)=4.
    # For one existing explicit soft phi the extra derivative tests a TWO-soft W component.
    f1,f2 = Q(4),Q(-4)
    assert (f2+Q(5,2)*f1)/4==Q(3,2)
    active_time = process_time()-start
    return {"chart":"exponential ten-dimensional Einstein metric; h* then diffeomorphism ghost",
            "source_Hessian_independent_log_check":chart_check,"spatial_sphere_dimension_at_10":8,
            "interpolation_nodes":len(nodes),"nonzero_even_monomials":len(pol),
            "cut_point_before_profile_trace_log":str(point),"cut_sphere_mean_at_D10":str(N10),
            "d_mean_dD_at_10":str(dN),"scalar_bubble_residue":str(bubble_pole),
            "single_profile_trace_log_residue":str(basic_pole),
            "evanescent_tensor_finite_per_unit_profile":str(eps_finite),
            "MSbar_rational_finite_per_unit_profile_excluding_scale_log":str(scalar_finite*basic_pole+eps_finite),
            "W_one_explicit_soft_residue":str(f1*basic_pole),
            "radion_derivative_one_explicit_soft_residue":str(f2*basic_pole),
            "projected_profile_one_explicit_soft_residue":str(Q(3,2)*basic_pole),
            "CPU_seconds_observed":round(active_time,4),
            "tensor_moments":{','.join(map(str,pow)):[str(x) for x in v] for pow,v in sorted(pol.items())}}


if __name__=="__main__":
    import json
    print(json.dumps(certificate(),indent=2))
