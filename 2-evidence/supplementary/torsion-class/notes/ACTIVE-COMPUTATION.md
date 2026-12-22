> Completed: all three target rank tests passed. See TORSION-CLASS.md and certificates/complex-coordinate-checks.json. The text below records the earlier work plan.

# Next computational route (active work)

The full nonlinear seven-form rank test is 45 -> 144 -> 415. A smaller sufficient route may use the field-number spectral sequence plus the component result:

* N=2: 14 -> 17 -> 18. Expected target lower ranks 8 and 9 would give zero middle cohomology.
* N=3: 31 -> 101 -> 195. Expected target lower ranks 27 and 73 would bound the middle cohomology by one. These are targets, NOT computed ranks. The preceding N=3 cochain has dimension four, so incoming rank cannot exceed 27 if its differential is injective.
* N=4: 0 -> 26 -> 202. Full rank 26 of the outgoing linear differential would exclude a leading quartic ambiguity.

If these bounds hold, remove quadratic natural ambiguities; the only possible cubic leading class is a line. The known standard law, with nonzero four-point component amplitude, must detect that line: its characteristic source begins at N=4, so its lower homogeneous h_(1,6) satisfies the same free equations. If its cubic class vanished, g_(0,4) would be naturally trivial through cubic order by the connecting formula, contradicting the known quartet. Thus the cubic line has nonzero component read. A homogeneous same-source deformation has zero component class by T2/protected calibration, so its cubic class vanishes. Quartic injectivity then finishes the natural induction. This route could prove rigidity without constructing all nonlinear differential entries, but the stated ranks and the connecting/detection argument must all be checked.

## Active script

scripts/seven_quartic_probe.py constructs exact integer metric-contraction candidates in the membrane-generator model h_a=U_ab v^b, U=s C Gamma_(2) s, at the generic pure spinor s_0=s_7=1. Families for v are B2*B5*F^4 and B5*B6*F^4. Exact modular evaluation rank plus the character upper bound would certify a 26-element basis. Its derivative is computed by replacing each F by QF. The first search found rank 25 of 26 after 20,000 trials, so it asserted INCOMPLETE; this is not a mathematical discrepancy. It was restarted with a new seed and broader allowed contraction cost, using the saved 25 patterns. No closure rank has yet been computed. The second process is currently running.

All scalar/tensor arithmetic is int64 with an explicit absolute bound below 2^63 at each binary contraction. The path planner is imported read-only from the public release; no entry point there is run. The script uses the read-only full_cubic_input.json solely for its exact 1408-dimensional gamma-traceless rho substitution. Its hash is recorded in the basis JSON. With -B, no bytecode is written into the public folder.

## Planned cubic computation

Exact sector counts are in certificates/seven-form-sectors.json.

Central N=3 sectors: F^2 W=11, F^2 DF=28, F rho^2=62. Build covariants at fixed pure s via U_ab times a vector polynomial of spinor degree four. For bosonic sectors use two spinor bilinears. For F rho^2 use one bilinear B_p and two s C Gamma_r rho factors, antisymmetrizing the two odd polarizations. Low-rank families from the public extended_cycle_patterns.py are useful, but no incomplete family is sufficient unless evaluation rank reaches the exact character bound.

The free physical derivative, in the conventions of the read-only classical code, can be evaluated as D=12Q:

    D F = 12 QF(rho),
    D rho = 6 Wmat(W)s - partial_a H12_b(F)s + partial_b H12_a(F)s,
    D W = 12 curvature_variation(Drho),
    D(DF) = 12 partial(QF(rho)).

QF is the integer 2*Gamma_(2)*rho map used in secondary_exact.py. H12 is twelve times the mixed torsion. Before relying on these relative units, check Q^2 rho=0 at the pure spinor on arbitrary admissible Drho fixtures, and all tensor/gamma trace constraints. The full-spinor convention-check script in the public archive explains the formulas, but its generated result is not in the packaged directory.

N=3 closure can be evaluated in two independent sectors: one odd polarization (F,W,DF,rho,Drho) and three independent rho polarizations for rho^3. Use at least 40 jet fixtures, giving 80 generic pure-spinor vector reads per sector. The incoming N=3 redefinitions have form U times B_p*(s Gamma_r rho)*F^2; derivative images of rank at least 27 suffice, so one need not compute a complete 31-column incoming basis if 27 independent images are directly certified.

Independent linear on-shell jets: F arbitrary330; rho arbitrary1408 using the read-only substitution; W arbitrary1144 via full_weyl_input.json; DF arbitrary3003 via full_gradient_input.json. Drho can be made from massless gravitino plane waves and transformed by exact Spin(6,5) rotors. At k=(1,1,0,...), slash=Gamma0-Gamma1, choose screen spinors phi_i=slash xi_i and set psi_i=9phi_i-Gamma_i sum_j eta_j Gamma_j phi_j (i=2..10), psi0=psi1=0. Then rho_ab=k_a psi_b-k_b psi_a, Drho_cab=k_c rho_ab. Products Gamma(v)Gamma(w) with integral v^2=w^2=1 give exact integral Lorentz rotations; the corresponding product of two reflections transforms vector indices and the spinor rotor transforms psi. This supplies varied null momenta without inverse momenta or floating-point fitting.

Quadratic central sectors: F D2F=2, (DF)^2=2, F DW=2, (DF)W=2, rho Drho=9. Incoming sectors F Drho=5, (DF)rho=7, W rho=2. Higher derivative symbols can similarly be sampled with exact plane waves (form polarizations in Lambda^3 of the 9-dimensional screen, graviton polarizations in traceless Sym^2 of the screen, and the above gravitino). Positive evaluation ranks can certify injectivity/rank lower bounds; sampled zeros alone cannot.
