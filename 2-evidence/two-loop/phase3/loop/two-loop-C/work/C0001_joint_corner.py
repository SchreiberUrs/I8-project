"""C1.1 (track C): exact joint-corner bookkeeping for a radial (xi) / short-time (tau) cutoff.

Elementary but exact receipts behind the C1.1 lemmas in REPORT-C-0001:
 (1) cap fractions of a degree-zero joint cutoff rho = phi(x/(kappa*y)) on the corner rectangle
     x = eps, y = delta (A's two-cap model is phi(s) = s/(1+s), kappa = 1);
     local operation (radial cap) gets 1 - phi(eps/(kappa*delta)), gluing contact gets phi(...);
 (2) separate agreement of the two caps under two ratios r1 != r2 holds iff the corner value Z = 0;
 (3) homogeneous corner components c * x^(e-1) * y^(-beta) on the apex side {x < kappa*y^alpha}:
     the corner integral is c*kappa^e/e * int_0^delta y^(alpha*e - beta) dy, so a finite,
     ratio-dependent corner term needs the resonance alpha*e = beta - 1 (log); e = 0 is the
     radially critical case (apex term at every tau).
sympy exact arithmetic; no loop integral is evaluated.
"""
import json
import sympy as sp

x, y, s, eps, dlt, kap, al, e, beta, y0 = sp.symbols('x y s epsilon delta kappa alpha e beta y0', positive=True)


def cap_fractions(phi, ratios):
    out = []
    for r in ratios:
        val = sp.nsimplify(phi.subs(s, r))
        out.append(dict(eps_over_kappa_delta=str(r), local_operation_weight=str(1 - val),
                        gluing_contact_weight=str(val), total=str(sp.simplify(1 - val + val))))
    return out


def check_A_two_cap():
    # A's rho = x/(x+y): oriented transition integrals on the caps x=eps (y: 0->delta) and y=delta (x: 0->eps)
    rho = x / (x + y)
    cap_x = sp.simplify(rho.subs({x: eps, y: dlt}) - rho.subs({x: eps, y: 0}))
    cap_y = sp.simplify(rho.subs({x: eps, y: dlt}) - rho.subs({x: 0, y: dlt}))
    assert sp.simplify(cap_x + dlt / (eps + dlt)) == 0
    assert sp.simplify(cap_y - eps / (eps + dlt)) == 0
    return dict(radial_cap=str(cap_x), short_time_cap=str(cap_y),
                abs_sum=str(sp.simplify(-cap_x + cap_y)))


def separate_agreement(phi, r1, r2):
    Z = sp.symbols('Z')
    w1, w2 = phi.subs(s, r1), phi.subs(s, r2)
    eqs = [sp.Eq(Z * (1 - w1), Z * (1 - w2)), sp.Eq(Z * w1, Z * w2)]
    sol = sp.solve(eqs, Z, dict=True)
    return dict(r1=str(r1), r2=str(r2), solutions=[str(d) for d in sol])


def corner_integral(ev, bv, av):
    """int_{y0}^{delta} dy y^(-beta) int_0^{kappa y^alpha} x^(e-1) dx, exact."""
    inner = sp.integrate(x**(ev - 1), (x, 0, kap * y**av))
    outer = sp.integrate(sp.expand_power_base(inner * y**(-bv), force=True), (y, y0, dlt))
    return sp.simplify(outer)


def resonance_table():
    rows = []
    for ev, bv, av in ((1, 2, 1), (2, 3, 1), (1, 3, 2), (1, 1, 1), (2, 2, 2), (1, 3, 1)):
        exponent = av * ev - bv + 1
        I = corner_integral(sp.Integer(ev), sp.Integer(bv), sp.Integer(av))
        lim = sp.limit(I.subs(y0, 0), dlt, 0, '+') if exponent > 0 else None
        I1, I3 = I.subs(kap, 1), I.subs(kap, 3)
        rows.append(dict(e=ev, beta=bv, alpha=av, alpha_e_minus_beta_plus_1=exponent,
                         class_=('resonant (log)' if exponent == 0 else
                                 'vanishing corner' if exponent > 0 else 'power divergent'),
                         corner_integral=str(I),
                         corner_limit_if_convergent=(str(lim) if lim is not None else None),
                         kappa1_minus_kappa3=str(sp.simplify(I1 - I3))))
    # e = 0: the inner radial integral diverges at the apex for every y (critical apex term)
    crit = sp.integrate(x**(-1), (x, sp.Symbol('x0', positive=True), kap * y))
    return rows, dict(e=0, inner_radial_integral_with_apex_cutoff_x0=str(sp.simplify(crit)),
                      meaning='radially critical: log(apex) at every proper time, not only at the corner')


def main():
    phi1 = s / (1 + s)
    phi2 = s**2 / (1 + s**2)
    ratios = [sp.Integer(1), sp.Integer(3)]
    rows, crit = resonance_table()
    out = dict(
        A_two_cap_check=check_A_two_cap(),
        cap_fractions=dict(phi_s_over_1_plus_s=cap_fractions(phi1, ratios),
                           phi_s2_over_1_plus_s2=cap_fractions(phi2, ratios)),
        separate_agreement_two_ratios=[separate_agreement(phi1, 1, 3), separate_agreement(phi2, 1, 3)],
        homogeneous_corner_components=rows,
        radially_critical_component=crit,
    )
    for d in out['separate_agreement_two_ratios']:
        assert d['solutions'] == ['{Z: 0}']
    print(json.dumps(out, indent=1))
    return out


if __name__ == '__main__':
    main()
