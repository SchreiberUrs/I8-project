# Reduced-to-physical normalization map

This note fixes the conversion for the universally certified connecting value r=1/108. The complete unit-anomaly certificate and its source-sector audits are recorded in ORDER2-EXPLICIT.md.

Let t0 = -i/8, c0 = i/8, and a = -c0^4/24 = -1/98304. The reduced linearized differential used by the replay scripts obeys Q^2 = -v.partial. Its flux variation has coefficient 2, and its Weyl contribution to Q rho is Wmat/2. The physical component differential has Qphys F = t0 QF with physical rho, while the Weyl contribution to Qphys rho has the same coefficient Wmat/2. Introduce rho_red = sqrt(t0) rho_phys and Qphys = sqrt(t0) Qred. Derivatives of rho scale in the same way. No choice of square-root sign enters the final result.

Write tauphys = t0 tau, Mphys = c0 mu. For the literal nineteen-term tensor Z, Z_red = t0 Z_phys since it contains two curls. If H is the reduced first lift, tau H = QZ, then

- h16_phys = (a/t0) Z_red;
- h25_phys = a/(t0 sqrt(t0)) H_red;
- Dv h16_phys + Qphys h25_phys = (a/t0)(Dv Z + QH)_red.

Thus if mu c_red = Dv Z + QH modulo a tau boundary, then c_phys = a/(t0 c0) c_red after the field substitution. If [c_red] = r [cstar_red] in the common cubic gauge quotient, both sectors of cstar contain two fermionic curls (one may be differentiated), so cstar_red = t0 cstar_phys. Consequently

    u = (a/c0) r = i r/12288.

The two physical reads are

    [s2 s27](Pi429 t)^1 = (38944/297) i r,
    [s7 s23](Pi4290 t)^0 = -(213568/33) i r.

Equivalently they are (159514624/99) u and -(874774528/11) u, as checked by torsion_units.py. These reads use theta = P eta E and ordinary commuting spinor monomials. The stored connecting-scalar files contain 12 c_red, so the detector evaluator divides those coefficients by 12 before taking its pairing. The scalar comparison must include the full gauge domain; ratios of individual monomials do not determine r.
