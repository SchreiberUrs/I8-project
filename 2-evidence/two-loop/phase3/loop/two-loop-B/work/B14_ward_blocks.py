"""Two exact components needed by the marked Ward sum: an Euler subterm and a finite lower bracket."""
from fractions import Fraction as Q
from itertools import product
import numpy as np
from B14_source_bubble import indices, source_terms, interpolate, mean, t8, strength, unit, metric


def euler_block():
    results = {}
    for src in ("physical_euler","complement_sum"):
        pol = interpolate({a:source_terms(a,source=src) for a in indices(5,3)})
        for z in ((1,-2,0,1,1),(0,1,1,-2,1)):
            assert source_terms(z,source=src,direct=True)==tuple(sum(v[j]*np.prod([int(x)**(2*m) for x,m in zip(z,k)],dtype=object)
                    for k,v in pol.items()) for j in range(2))
        results[src] = mean(pol,10)
    (physical,dphysical),(residual,_) = results.values()
    scalar_pole = Q(8,105)
    cross = -Q(1,2)
    # s_D h* on the fixed strict external h is E22+eta_hat/8. Rotations in the D-5
    # unmarked spatial dimensions reduce the complementary projection by (D-10)/(D-5).
    evanescent_action = (cross*scalar_pole)*(-Q(2,8*5))*residual
    assert physical and residual and evanescent_action
    # Check the continued linearized Euler tensor at three integer ambient dimensions.
    for D in (10,11,14):
        eta = np.diag(np.array([-1]+[1]*(D-1),dtype=object))
        k = np.zeros(D,dtype=object)
        k[0],k[4]=-2,-1
        k2 = k@eta@k
        barred=eta.copy()
        barred[10:,10:]=0
        B=np.zeros((D,D),dtype=object)
        B[2,2]=1
        h=Q(2,k2)*(B-barred*Q(1,8))
        trace = np.trace(eta@h)
        assert list(k@h)==list((k@eta)*trace/2)
        E=Q(k2,2)*(h-eta*trace/2)
        assert np.array_equal(E,B+(eta-barred)*Q(1,8))
    return {"physical_E22_cut_mean":str(physical),"physical_cut_d_dD":str(dphysical),
            "sum_over_residual_Eii_cut_mean":str(residual),
            "single_profile_free_Euler_pole":str(cross*scalar_pole*physical),
            "finite_tangential_tensor_contribution":str(cross*scalar_pole*(-2)*dphysical),
            "finite_extra_from_continuing_sD_on_antifield":str(evanescent_action),
            "one_soft_W_extra_from_sD":str(4*evanescent_action),
            "extra_radion_derivative_on_same_read":str(-4*evanescent_action),
            "scope":"free Euler term from the marked source bubble and its pole counterpart, positive Euler sign"}


def marked_graviton_current():
    # Open leg k1 of sigma2*t8t8R4. Compute every symmetric component in the 7 directions
    # supporting the data, including an unused axis. Every additional transverse diagonal is identical.
    k=[np.array(x,dtype=np.int64) for x in ((5,5,0,0,0,0,0),(5,-5,0,0,0,0,0),
                                              (-5,3,4,0,0,0,0),(-5,-3,-4,0,0,0,0))]
    invs=[-int((k[0]+r)@(metric*(k[0]+r))) for r in k[1:]]
    den=5**8  # each t8 carries four powers of momentum; the code builds their product
    sigma2=sum(Q(v,25)**2 for v in invs)
    current=np.zeros((7,7),dtype=object)
    for b,c,d in product((3,4),repeat=3):
        sign=(-1)**sum(x==4 for x in (b,c,d))
        trailing=[strength(v,unit[x]) for v,x in zip(k[1:],(b,c,d))]
        vec=np.array([t8(strength(k[0],w),*trailing) for w in unit],dtype=np.int64)
        current+=sign*Q(1,den)*np.outer(vec,vec).astype(object)*sigma2
    B=current[3,3]
    base=np.outer(unit[3],unit[3])-np.outer(unit[4],unit[4])
    assert B and np.array_equal(current,B*base.astype(object))
    return B,sigma2


def scalar_kinetic_check(D, B):
    # Direct Hessian of sqrt(g) g^{-1} at h=0 on each sewn off-diagonal polarization.
    eta=np.diag(np.array([-1]+[1]*(D-1),dtype=object))
    p=np.zeros(D,dtype=object)
    q=np.zeros(D,dtype=object)
    p[0],p[1],p[3]=Q(5,8),-Q(3,8),-Q(1,2)
    q[0],q[1],q[3]=-Q(13,8),-Q(5,8),-Q(3,2)
    assert p@eta@p==q@eta@q==0 and (p+q)@eta@(p+q)==4
    sourceB=np.zeros(D,dtype=object)
    sourceB[3],sourceB[4]=B,-B
    A=np.zeros(D,dtype=object); A[3]=1
    tot=Q(0)
    for i in range(D):
        if i==3: continue
        H=np.zeros((D,D),dtype=object); H[3,i]=H[i,3]=1
        X=eta@H
        assert np.trace(X)==0
        scalar_hessian=(p@eta)@(X@X@eta)@(eta@q)
        comm=X@np.diag(A)-np.diag(A)@X
        source_hessian=Q(1,3)*np.trace(np.diag(sourceB)@(X@comm-comm@X))
        propagator=Q(eta[i,i],2)
        tot+=source_hessian*scalar_hessian*propagator**2
    assert tot==B*Q(3*D+5,24)
    return tot


def lower_bracket():
    B,sigma2=marked_graviton_current()
    n10=scalar_kinetic_check(10,B)
    n11=scalar_kinetic_check(11,B)
    assert scalar_kinetic_check(13,B)-n10==3*(n11-n10)
    # The pure unmarked one-loop source coefficient is sewn to the marked energy-momentum current.
    # The loop transfer is spacelike P^2=4. Positive Euclidean scalar bilinear convention.
    cross_pole=(-Q(1,2))*(-Q(8,105))
    H=lambda n:sum((Q(1,k) for k in range(1,n+1)),Q(0))
    residue=cross_pole*n10
    epsilon_finite=-2*cross_pole*(n11-n10)
    finite=residue*(2*H(7)-H(3))+epsilon_finite
    return {"squared_invariant_sum_sigma2":str(sigma2),"marked_current_B33_minus_B44_profile_coefficient":str(B),
            "ordinary_source_scalar_loop_mean_D10":str(n10),"d_mean_dD":str(n11-n10),
            "single_profile_bracket_pole_and_scale_log_coefficient":str(residue),
            "tensor_evanescent_finite":str(epsilon_finite),
            "single_profile_MSbar_finite_at_mu_squared_equal_4":str(finite),
            "one_explicit_soft_W_finite":str(4*finite),"extra_radion_derivative_finite":str(-4*finite),
            "projected_one_soft_finite":str(Q(3,2)*finite),
            "scope":"one source term of (Gamma1,W) after the chosen pure lower MS subtraction; local finite restoration and other diagrams enter the full bracket"}


def certificate():
    return {"differentiated_marked_pole_Euler_block":euler_block(),"finite_lower_bracket_block":lower_bracket()}


if __name__=="__main__":
    import json
    print(json.dumps(certificate(),indent=2))

