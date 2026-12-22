> The rank hypotheses below have now all been certified: (8,9), (27,73), and 26. The lemma therefore proves T3, as written out in TORSION-CLASS.md.

# Field-number reduction lemma (conditional on the two lower rank tests)

The quartic rank is now proved; the quadratic and cubic ranks in this note are still hypotheses until their certificates exist.

Let N count intrinsic free physical tensors F, rho, W and their irreducible vector derivatives. The natural jet algebra has a finite filtration at each engineering weight. Classical nonlinear rheonomy and derivative commutators preserve or increase N. The leading spinorial differential is the free one evaluated by the rank scripts.

Assume the following exact lower ranks:

* N=2: rank(incoming) >= 8 and rank(outgoing) >= 9, with central dimension 17.
* N=3: rank(incoming) >= 27 and rank(outgoing) >= 73, with central dimension 101.
* N=4: rank(outgoing)=26, with central dimension 26 (already certified).

Universal d_F^2=0 then gives zero quadratic cohomology and cubic cohomology of dimension at most one. Nonzero minors alone suffice for these bounds; no sampled zero is used as proof of the complex identity.

## Why the possible cubic line is detected by the component quartet

First normalize h_(0,7)=0 in the standard inhomogeneous solution. Its characteristic source X8 has N>=4 in every bidegree: each classical curvature factor has at least one physical tensor. Consequently its h_(1,6) is a homogeneous tau/spinorial cycle through N=3.

Use quadratic acyclicity to remove its N=2 h_(1,6) by a natural six-form redefinition, including all the higher-field pieces of that same redefinition. Suppose its N=3 class were also a free boundary. Remove it as well. One would then have h_(1,6)=0 modulo N>=4.

Through N=3, the next two Bianchi equations say that h_(2,5) is tau-closed and

    d_s h_(2,5) + tau h_(3,4) = Theta2 g_(0,4).

The membrane-module identity H_tau^(2,q)=Theta2 R_(q-2) therefore makes g_(0,4) spinorially exact through N=3. Subtract the corresponding full natural three-form redefinition, with the accompanying seven-form shift. The algebraic four-form reconstruction then makes the geometric deformation trivial through N=3.

The last assertion is the G_(0,4)=0 theorem of Howe--Tsimpis, hep-th/0305129, section 4, especially (40)--(47), together with its first-order reconstruction (48)--(53). Its sections are constant representation-theoretic maps and derivatives of local tensors, so the conclusion preserves naturality, weight and the field-number filtration. It is not an appeal to a normal-coordinate isomorphism for two arbitrary laws.

The component deformation would consequently have no cubic equation correction and hence no four-point contact. This contradicts the nonzero standard R^4 quartet. Thus the cubic class of the standard solution is nonzero. Under the rank bounds above it spans the one possible cubic line.

Now take a homogeneous difference of two laws with the same source. T1/T2 and the protected source calibration give zero ordinary component class. Its quadratic h_(1,6) can be removed. Its cubic class is c times the standard cubic class. Their difference is zero through N=3 up to natural redefinitions, so the same low-degree Bianchi/reconstruction argument identifies its four-point contact with c times the nonzero standard quartet. Therefore c=0. This comparison only uses the standard solution through N=3; it does not pretend that the full standard solution is a homogeneous seven-form cycle.

After removing the cubic boundary, quartic injectivity kills the last possible h_(1,6) class. There are no N>4 terms at coefficient weight four. Tau-exact pieces are removed by the (2,4) component of a natural six-form redefinition. The reduction in NATURAL-LIFT.md now makes g_(0,4) exact, then trivializes the full geometry and G4. Any residual natural closed G7 correction can itself be subtracted under the allowed flux equivalence.

This would establish T3 and close rigidity. If either lower rank bound fails or is not certified, this lemma is only a conditional reduction, not a proof of rigidity.
