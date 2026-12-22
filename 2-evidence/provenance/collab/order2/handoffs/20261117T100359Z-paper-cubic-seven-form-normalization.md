# The cubic seven-form fails its historical normalization test

The first-order seven-form table `cubic19.json` exports nineteen coefficients for a tensor (Z_a) and prescribes (-Z_a/1296) in its stripped curvature units. Its own designated derivative gives ((QZ)_8=(QZ)_9=128/9); the required read in the same units is 768. The residual is (768-128/9=6784/9). This is a disagreement with an unpublished formula. It has not been observed in a published first-order coefficient.

The spinor has masks 0 and 7, and the flux has (f_{468,10}=f_{5689}=1). The gamma-traceless curl and quartic normal solution are distributed in `paper/code/lower_descent/secondary_witness_independent.json`. The quartic primitive contributes zero to this coframe read independently of its normal kernel. In the component coframe (c_0=i/8) the characteristic source is (1/6912). Thus the coefficient of (E^aZ_a) in this representative must be (-1/98304) on this jet. The printed coefficient would give (1/(54\cdot6912)) for the left-hand side. These numbers refer to the one-odd-parameter polarization.

Run `python -B seven_cubic.py` and `python -B confirm_signed_witness.py` in [the lower descent archive](../paper/code/lower_descent/). The former constructs the characteristic derivative and the spinorial variation of the curl; the latter reuses the designated derivative while contracting the nineteen signed operators. The historical packaging code divides every fitted coefficient by 54 and then retains the original denominator. A universal repair still requires checking the full polynomial equations, including their quotient by boundaries.

**Consequence for the paper.** Section 3 and Open points now give the counterexample. Unit-anomaly extraction of the four-spinor class and its torsion descendants is suspended. The exact hook response per unit of an independently specified four-spinor tensor remains available with all 2113 rows of its identity. The existence argument constructs an eleven-form primitive of (G_4X_8) starting at vector degree three; that argument uses the range equation at ((0,8)), and never invokes this cubic seven-form candidate. The six-wave Ward columns do not call the seven-form descent.

The newest decision is CONTINUE in the 11:00Z review. Independent work on archive portability and the compiled-paper referee passes continues. The common-chart and classical-quotient independent reviews are outstanding.

## Strategy reflection

1. A pure-spinor jet where the quartic ambiguity has vanishing read isolates the coefficient that the Bianchi identity actually tests.
2. Contracting the original derivative with the exported integers distinguishes a packaging error from a choice of Clifford signs or coframe convention.
3. A single counterexample rejects the printed coefficient. A single repaired value cannot establish the full connecting class or determine the physical torsion hooks.
4. Restart the source-normalized descent from the undivided fit and its exact polynomial residuals. Keep the conditional hook computation available separately while the article and replay archive undergo review.
