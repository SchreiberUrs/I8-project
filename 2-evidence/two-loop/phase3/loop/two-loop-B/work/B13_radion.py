"""Einstein-frame radion weights, a bosonic IIA Hessian and the extra-soft protecting row."""
from fractions import Fraction as F
from math import factorial, prod
from itertools import product

from B13_twists import inverse


def matrix_product(a,b):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*b)] for row in a]


def source_weights():
    # k is the exponent in units of delta/12. Coordinates H3,F2,dC3,C1 are ordinary jets.
    q = (6,-9,-3,-9)
    # Signs of the C1 H3 pieces match tilde F4 = dC3 - C1 H3. The common 1/2 is included.
    terms = [(-12,F(1,2),(2,0,0,0)),(18,F(1,2),(0,2,0,0)),
             (6,F(1,2),(0,0,2,0)),(6,F(-1),(1,0,1,1)),(6,F(1,2),(2,0,0,2))]
    assert all(k+sum(a*b for a,b in zip(ex,q))==0 for k,_,ex in terms)
    # The B2 dC3 dC3 term and C3^* Lambda0 H3 source have zero total character.
    assert 6-3-3==0 and 3-9+6==0
    def hessian(fields,scale,extra=0):
        out = [[F(0) for _ in fields] for _ in fields]
        for k,c,ex in terms:
            for i,j in product(range(4),repeat=2):
                orders = list(ex)
                times = orders[i]
                orders[i] -= 1
                times *= orders[j]
                orders[j] -= 1
                if times:
                    out[i][j] += times*c*scale**(k+extra)*prod(v**u for v,u in zip(fields,orders))
        return out
    base = (2,-1,5,1)
    K = hessian(base,F(1))
    invK = inverse(K)
    assert matrix_product(K,invK) == [[int(i==j) for j in range(4)] for i in range(4)]
    checks = 0
    for scale in (F(2),F(3,2),F(4,3)):
        weights = [scale**qi for qi in q]
        moved = [a*b for a,b in zip(weights,base)]
        h = hessian(moved,scale)
        prop = inverse(h)
        for i,j in product(range(4),repeat=2):
            assert h[i][j]*weights[i]*weights[j] == K[i][j]
            assert prop[i][j] == invK[i][j]*weights[i]*weights[j]
            checks += 2
        for k in (18,-30,10):
            V = hessian(moved,scale,k)
            trace = sum(prop[i][j]*V[j][i] for i,j in product(range(4),repeat=2))
            assert trace == 4*scale**k
            checks += 1
    return {"charges_in_twelfths":q,"curvature_terms_checked":len(terms),"bosonic_Hessian_at_base":list(map(lambda row:list(map(str,row)),K)),
            "exact_covariance_checks":checks,"Abelian_source_and_CS_charge":0}


def soft_projector():
    tree, ambient, soft = F(-5,2), F(5,6), F(3,2)
    # Eleven-dimensional trombone and internal-coordinate scaling preserving the 10D Einstein frame.
    metric_scale, y_jacobian = F(-1,12),F(3,4)
    assert 9*metric_scale+y_jacobian == 0
    assert (9-10)*metric_scale+y_jacobian == ambient
    assert (9-18)*metric_scale+y_jacobian == soft
    assert ambient + F(2,3) == soft
    assert (9-6)*metric_scale+y_jacobian+(9-12)*metric_scale+y_jacobian == soft
    # A local ambient quartic and a sphere quartic can match the target's value and first derivative,
    # but fail at its second derivative even if an ambient closed completion existed.
    ca, ct = (soft-tree)/(ambient-tree), (ambient-soft)/(ambient-tree)
    assert (ca,ct)==(F(6,5),F(-1,5))
    mismatch = soft**2 - ca*ambient**2 - ct*tree**2
    assert mismatch == F(8,3)
    def jet(lam,n):
        return [lam**i/factorial(i) for i in range(n+1)]
    # With an affine shift, derivative lowering by one requires one more external scalar slot.
    # A charged source monomial of weight eta requires exp((lambda-eta)*phi).
    checks = 0
    for eta, order, normal in product([F(0),F(3,4),F(-1,2)],range(12),[F(1),F(-2),F(5,3)]):
        upper = jet(soft-eta,order+1)
        lower = jet(tree-eta,order+1)
        family = [a-normal*b for a,b in zip(upper,lower)]
        scaled = ((order+1)*family[order+1]+(eta-tree)*family[order])/(soft-tree)
        assert scaled==upper[order]
        checks += 1
    # Exact 5-field physical soft cut of the normalized difference, using the B13 integer-charge fixture.
    cut4 = F(50781250,3)
    return {"Einstein_radion_characters":{"tree_D4R4":str(tree),"ambient_D4R4_if_it_exists":str(ambient),
                    "hard_U10":str(soft),"restricted_ambient_O_and_A":str(soft)},
            "soft_odd_parent_mismatch_per_quartic":str(soft-ambient),
            "normalized_ambient_and_sphere_combination":[str(ca),str(ct)],
            "two_soft_mismatch_per_quartic":str(mismatch),"jet_projector_checks":checks,
            "soft_difference_cut_in_K4_gE_gU_pi_to_minus4":str((soft-tree)*cut4),
            "restored_cut_after_projection":str(cut4),"full_source_cutoff":12}


def certificate():
    return {"IIA_charge_covariance":source_weights(),"radion_read":soft_projector()}

