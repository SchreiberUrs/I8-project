# REPORT — Five-dimensional minimal supergravity with A∧tr(R∧R) as a test of the I8 machinery

Answer to `BRIEF-5d-sugra.md` of 20 November 2026. Written without access to the project; all computations are
in the accompanying `scripts/` and replay with `run_all.sh` in under a minute.

Notation. A is the graviphoton (W in the brief and in hep-th/0611329). "Paper 3" is the background draft
supplied with the first brief. "Toy report" is `REPORT-toy-model.md`. O₅ and Â₂ are the five-dimensional
counterparts of O and Â₂ of paper 3; s = (S₀, ·).

Status labels, as requested: **[computed exact]**, **[proved]**, **[assumptions]** (rests on stated assumptions,
including statements taken from cited papers and not re-derived), **[heuristic]**, **[not done]**.

Everything here is about five dimensions. It is control or calibration material and is not evidence about
eleven dimensions. Statements about M-theory or string theory are marked *context*.

---

## 0. Verdict

**Five-dimensional minimal supergravity with A∧tr(R∧R) can be used as a control (a null test) of the I8
machinery, on both the classical and the two-loop side. It cannot calibrate answer (b).**

1. **Counting.** With κ₅² of length dimension three and β of length dimension two, the weight is 3L + 2j, and
   weight six has exactly the sectors (L, j) = (0, 3) and (2, 0) **[computed exact]**. The proviso of
   Proposition 3.1 of paper 3 becomes: no independent coupling of weight 1 or 3. For terms with a bosonic part
   this follows from the physical parity of the theory, for any prescription that respects it (§1.2)
   **[proved]**; purely fermionic invariants were not examined **[not done]**.

2. **Classical side.** On the branch obtained from the off-shell Weyl-squared invariant, O₅ = (S₁, S₂) is exact:
   O₅ = −sS₃ with S₃ produced by eliminating the auxiliary fields to third order in β **[assumptions]**. The
   assumptions are the existence of the complete off-shell invariant (bosonic part: hep-th/0611329; with all
   fermions: arXiv:2311.00679), and the standard theorem on elimination of auxiliary fields in the antifield
   formalism. The mechanism was checked exactly in a small BV model (script 04) **[computed exact]**. The
   result is a statement about that branch. It is not a statement that the local BV cohomology vanishes, and it
   does not cover a second-order term S₂ + H₂ whose H₂ has no off-shell origin.

3. **Two-loop side.** Â₂ is a property of pure five-dimensional minimal supergravity; it does not involve β.
   Because [O₅] = 0 for every b on the off-shell branch, the class equation reduces to [Â₂] = 0. Overall
   two-loop poles exist graph by graph (ρ₅(2,2,1) = π/3, ρ₅(3,1,1) = −π/6) **[computed exact]**. Whether the
   two-loop amplitude with eight supercharges is finite in D = 5 is open in the literature I could find, and
   does not decide the class either way (§3.4). [Â₂] = 0 is what I expect **[heuristic]**; I found no proof and
   no established Ward-preserving prescription.

4. **Is it discriminating?** As a null test, yes, with one condition that has to be computed first: the
   five-dimensional detector must have something to detect (a nonzero annihilator on the classical side, a
   nonzero candidate space on the two-loop side). If those spaces are zero, a pass is vacuous. 5D weight six is
   above the rank threshold of §6.3 of the toy report: six antisymmetrized slots, four external vectors,
   available from three points on, with finite remainders such as −(π/60)·G₄ **[computed exact]**. The
   five-dimensional spin algebra has the same trace obstruction as the eleven-dimensional one
   **[computed exact]**.

5. **The sharpest test.** Three steps, in order of cost (§4.6):
   (i) a constructive classical certificate, S₃ at lowest valence from the off-shell action, together with the
   ported detector returning zero on a detector space of stated nonzero dimension;
   (ii) a scheme-difference test at two loops: the plane prescription of paper 3 against integer-dimensional
   (Siegel) reduction on the same five-dimensional reads, which must differ by a coboundary and, if §6.3 of the
   toy report is right, only in the Gram sector with computable coefficients;
   (iii) the full two-loop null measurement of [Â₂] for pure 5D minimal supergravity.
   **Forecast** (§5.2): machine time is not the constraint for any of the three (scaling estimates between
   10⁻¹⁸ and 10⁻¹² of the eleven-dimensional figure); the cost is in building the five-dimensional inputs.

6. **Variants that could return (b).** I found none in odd dimension **[heuristic]**. A sibling that could
   return (b) needs three things at once: no descent-type anomaly, a deformation parameter that is not the value of a
   scalar field, and no strict off-shell completion. Half-maximal theories fail the second (a dilaton grading
   separates the classical from the two-loop sector), minimal 5D fails the third. Six-dimensional (1,0)
   supergravity with a Green–Schwarz term is a positive control of the class-equation logic at (L, j) = (1, 2),
   but of the descent type and in even dimension (§4.5).

One correction to the literature list of the brief: arXiv:2312.17219 is a paper on two-loop N = 1
super-Yang–Mills amplitudes. The supergravity statements quoted from it are remarks in its conclusions (§3.3).

| Item | Answer in one line | Status |
|----------------|------------------------------------------|------------------------------------------|
| T1 counting | only (0,3) and (2,0) at weight 6 | computed exact; proviso: proved for bosonic terms, fermionic not done |
| T1 class equation | sB₆ + Â₂ + b³O₅ = 0, with Â₂ independent of b | assumptions (those of Prop. 3.3 of paper 3) |
| T1 other invariants | change the branch at order β², not the class on off-shell-born branches | assumptions; mechanism computed exact in a model |
| T2 [O₅] = 0 | yes on the off-shell-born branch, by explicit primitive | assumptions |
| T2 detector | isotropic 2-plane, four to seven physical fields; power unknown | heuristic; not done |
| T3 poles | graph-level overall poles exist | computed exact |
| T3 literature | all three items confirmed as statements in the literature; no primary source traced for the pure-gravity item | assumptions (literature) |
| T3 class of Â₂ | expected zero | heuristic |
| T4 threshold | 5D weight 6 is above it | computed exact (scalar criterion) |
| T4 variant for (b) | none found in odd dimension | heuristic |
| T5 computation | six scripts | computed exact |
| T5 forecast | feasible; cost is in the inputs | estimate |

---

## 1. Set-up and counting (T1)

### 1.1 Fields and couplings

Fields: fünfbein e, a gravitino $\psi^i$ ($i = 1, 2$, symplectic Majorana, a doublet of SU(2)$_R$), and the graviphoton A.
On-shell states 5 + 3 + 8 = 16, little group SO(3), gamma matrices 4×4. Bosonic two-derivative Lagrangian

$$e^{-1}L_0 \;=\; \frac{1}{2\kappa_5^2}\Big[\, R \;-\; \tfrac14 F_{\mu\nu}F^{\mu\nu} \;-\; \frac{1}{12\sqrt3}\,\epsilon^{\mu\nu\rho\sigma\lambda} A_\mu F_{\nu\rho} F_{\sigma\lambda} \Big],$$

equivalently R∗1 − ½F∧∗F − (1/(3√3)) A∧F∧F. The magnitude 1/(12√3) agrees with arXiv:0812.3572, eq. (3); the
sign depends on orientation and metric conventions. The Chern–Simons coefficient is fixed by supersymmetry. There
is no scalar and no free parameter other than κ₅.

Gauge symmetries: diffeomorphisms, local Lorentz, U(1), local supersymmetry. In this on-shell formulation the
algebra closes only on the gravitino field equation, so the BV action is quadratic in antifields.

Deformation: βS₁ = (β/2κ₅²) ∫ [ A∧tr(R∧R) + supersymmetric completion ]. The completion contains the square of
the Weyl tensor; in hep-th/0611329, eq. (3.10), the two leading terms appear with relative weights
(1/16) ε W R R and (1/8) M C², with M the scalar of the vector multiplet, constant on shell. A is dimensionless
here, so β has length dimension two.

Structural parallel with eleven dimensions (for orientation only):

| | 11D (CJS) | 5D minimal |
|--------------------------|-------------------------------------|-------------------------------------|
| form field, classical CS term | C₃, C∧G∧G | A, A∧F∧F |
| deformation | C∧I₈ with R⁴ completion, weight 6 | A∧tr(R∧R) with Weyl² completion, weight 2 |
| dual Bianchi identity | dG₇ = ½G₄∧G₄ + β I₈ | dH₃ ∝ F∧F + β tr(R∧R) |
| lowest valence of S₁ | 4 (R⁴); characteristic vertex quintic | 3; characteristic vertex cubic |
| off-shell formulation | none known | yes (superconformal) |
| moduli | none | none |
| maximal isotropic plane, ambient plane | 5, 10 (+1 normal) | 2, 4 (+1 normal) |
| rank threshold (slots) | 12 | 6 |

The quadratic part of S₁ is proportional to the free field equations. In D = 5, C² = Riem² − (4/3)Ric² + (1/6)R²,
and Riem² differs from the Gauss–Bonnet density, whose expansion starts at cubic order, by Ricci terms. So after
a field redefinition S₁ starts at valence three and the free data are unchanged **[proved, elementary]**.
Script 05 confirms that the A–h–h vertex of A∧tr(R∧R) is gauge invariant and nonzero on complex three-point
kinematics **[computed exact]**.

### 1.2 Weights and sectors

Relative derivative weight of a graph: $r = 3L + \sum_v 2j_v$. With $t = \hbar^{1/3}$ and
$\beta = b\,(\hbar\kappa_5^2)^{2/3}$, a connected graph with L loops and total insertion order j is of order
$t^{3L+2j}$. The solutions of 3L + 2j = W for W ≤ 6:

| W | 0 | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---|---|---|---|---|---|---|
| (L, j) | (0,0) | none | (0,1) | (1,0) | (0,2) | (1,1) | (0,3), (2,0) |

**[computed exact, script 00]**. The same script confirms that the pattern "(0,3) and (2,0) and nothing else"
occurs, for 3 ≤ D ≤ 11, only for D = 5 with w = 2, D = 8 with w = 4 and D = 11 with w = 6.

As in Proposition 3.1 of paper 3 this needs two provisos.

*No one-loop poles.* In odd dimension one-loop ultraviolet Taylor coefficients have gamma functions at
half-integral argument, so mass-independent subtraction produces no logarithmic pole. Same argument as in 11D.

*No independent coupling of odd weight.* A one-loop graph at weight six would need insertions of total weight
three: one coupling of weight 3, or S₁ together with a coupling of weight 1. In 11D the corresponding statement
(weight nine) rests on the low-weight classification of the order-three paper. In 5D part of it is elementary:

> **Lemma (parity).** Let a local Lorentz-invariant bosonic density be built from ε ($n_\epsilon$ = 0 or 1), field
> strengths F, curvatures, covariant derivatives, and at most one undifferentiated A in a Chern–Simons-type
> term. Let $n_A$ be its number of A's and $m$ its number of derivatives. Then $m \equiv n_A + n_\epsilon \pmod 2$.

*Proof.* With $n_F$ field strengths, $n_R$ curvatures, $n_\nabla$ covariant derivatives and $n_a$ undifferentiated
A's, the number of indices $5n_\epsilon + 2n_F + 4n_R + n_\nabla + n_a$ is even, so
$n_\nabla \equiv n_\epsilon + n_a$. Then
$m = n_F + 2n_R + n_\nabla \equiv n_F + n_a + n_\epsilon = n_A + n_\epsilon$. □

S₀ and S₁ are invariant under a reflection combined with A → −A (the same "physical parity" as in Remark 4.2 of
paper 3, with C replaced by A). A density is even under it exactly when $n_A + n_\epsilon$ is even. So every bosonic
density that respects physical parity has an even number of derivatives and even weight, and every bosonic
density of weight 1, 3 or 5 is odd under it **[proved]**. If the prescription respects physical parity, no
such term is generated and none needs to be added. There is also no gravitational Chern–Simons five-form, so the
11D example of a weight-nine density has no counterpart here.

What this leaves open: supersymmetric invariants of weight 1 or 3 whose bosonic part vanishes identically, and
the same index count in the presence of fermion bilinears **[not done]**. A project-side check would be the 5D
version of the low-weight classification, restricted to these.

### 1.3 The class equation in five dimensions

Transcribing Proposition 3.3 of paper 3 with its assumptions (admissible scheme, matched lower data, restored
lower Slavnov identities at orders t³ and t⁵, the counting above): the restored effective action satisfies the
weight-six Slavnov identity if and only if there is a local functional B₆ of ghost number zero with

  sB₆ + Â₂ + b³ O₅ = 0.

| Term | 5D meaning | Normalization |
|-------|----------------------------------------------------------|-----------------------------------|
| O₅ | (S₁, S₂), the β³ coefficient of ½(S, S) for S = S₀ + βS₁ + β²S₂. Ghost number one, weight 6; as a density it has eight derivatives (R⁴ type). | S₁ normalized by the coefficient of A∧tr(R∧R) as in §1.1 |
| Â₂ | $s\hat\Gamma_2 + \tfrac12(\hat\Gamma_1, \hat\Gamma_1)$ at weight 6: the pure two-loop breaking of 5D minimal supergravity with action S₀. | no β; loop factor (ℏκ₅²)² = t⁶κ₅⁴ |
| B₆ | local weight-six counterterms, including any R⁴-type two-loop pole counterterm, and the classical S₃ | free |
| b | $\beta/(\hbar\kappa_5^2)^{2/3}$; a free real number in 5D supergravity | see below |

Status: **[assumptions]**, the same as in paper 3; I did not re-derive the proposition.

Three remarks.

(a) *The lower identities involve S₁.* Order t⁵ is the one-loop graph with one insertion of S₁ (the "degree-five
one-insertion Ward equation" of paper 3). It has no pole in odd dimension but is part of the lower restoration.

(b) *b is free, and Â₂ does not know about it.* In 11D the class equation, if it holds, fixes b³ in terms of a
pure-supergravity number. In 5D the classical theory exists for every b on the off-shell branch (§2), so the
equation cannot fix b and reduces to [Â₂] = 0, a statement about pure 5D minimal supergravity. This is the
precise sense in which 5D is a control. *Context:* in the conditional M-theory picture b is proportional to
c₂·J of the Calabi–Yau threefold and takes many values, which fits a class equation that does not fix b.

(c) *Absolute normalization of b.* Translating the coefficient $c_I$ of hep-th/0611329 into β requires the
normalization of the two-derivative action and of W in that paper and the project's conventions for S₁.
I did not fix it **[not done]**. Nothing in this report depends on it.

### 1.4 The other four-derivative invariants

Off shell there are three independent four-derivative invariants: the Weyl-squared invariant, a Ricci-tensor-squared
invariant and a scalar-curvature-squared invariant (arXiv:1306.1540; arXiv:1410.8682; arXiv:2311.00679, which
states that there are three). On shell and up to field redefinitions there is one: arXiv:2603.21459, Sec. C,
speaks of a "unique supersymmetric four-derivative extension", and arXiv:2201.04690 reaches the same conclusion
for the gauged theory **[assumptions: literature]**. The A∧F∧F coupling has two derivatives and a coefficient
fixed by supersymmetry. It belongs to S₀ and cannot be shifted at order β for dimensional reasons.

Consequences:

* *Order β.* S₁ is unique up to s-exact terms. Adding a Ricci-type invariant to S₁ is, on shell, a canonical
  transformation at order β.
* *Order β².* That canonical transformation, or equivalently the choice of off-shell combination, changes S₂ by
  a closed term H₂ of weight four (six derivatives). The obstruction cochain changes by (S₁, H₂). This is
  Remark 3.2 of paper 3: a homogeneous term in S₂ changes the branch.
* *Order β³.* For every H₂ that comes from a strict off-shell invariant, the new cochain is again exact,
  because the corresponding off-shell action still solves the master equation exactly. Script 04, part (5),
  shows this in a model: adding a second off-shell invariant at order β² gives H₂ ≠ 0 with sH₂ = 0,
  (S₁, H₂) ≠ 0, and (S₁, H₂) = −s(S₃′ − S₃) **[computed exact]**.

So the Ricci-type invariants and the choice of off-shell formulation do not change the problem. They move the
solution within a family of unobstructed branches, and at the level of the class they only contribute to sB.
The one thing that would change the problem is an H₂ with no strict off-shell origin (§2.3 (c)).

---

## 2. The classical side (T2)

### 2.1 Statement and argument

> **Proposition (conditional).** Assume:
> (C1) a set of fields containing (e, ψ, A), with local symmetries whose algebra closes without field
> equations and does not depend on β, and local functionals $S_0^{\rm off}$ and $S_1^{\rm off}$ invariant under them;
> (C2) every further field is either a compensator, shifted by one of the additional local symmetries
> (dilatation, special conformal, S-supersymmetry, SU(2)$_R$), or a generalized auxiliary field of $S_0^{\rm off}$: its
> field equation can be solved for it, possibly jointly with a partner, by inverting an operator whose inverse
> is again a differential operator (in the simplest case an invertible matrix without derivatives).
> Then S₀ + βS₁ has a local on-shell completion to all orders in β, and in particular O₅ = (S₁, S₂) = −sS₃.

*Argument.* Step (i): by (C1) the off-shell BV action
$S^{\rm off} = S_0^{\rm off} + \beta S_1^{\rm off} + \ldots$, where the dots are antifield terms that are
independent of β and linear in antifields, satisfies $(S^{\rm off}, S^{\rm off}) = 0$ exactly. Off shell the deformation stops at first order.
Step (ii): compensators and the ghosts of the symmetries that shift them are contractible pairs; removing them is
a gauge fixing. Step (iii): for generalized auxiliary fields $y$, the reduced functional
$S_{\rm red}(\varphi, \varphi^*) = S(\varphi,\, y(\varphi, \varphi^*),\, \varphi^*,\, y^* = 0)$, with $y$ the
solution of $\partial S/\partial y = 0$, again satisfies the master equation (Henneaux, Phys. Lett. B 238 (1990)
299; no arXiv number). Over formal power series in β the solution exists and is local order by order, because only
the β⁰ operator is inverted. Step (iv): expanding $S_{\rm red}$ in β gives S₀ + βS₁ + β²S₂ + β³S₃ + …, each term
local, and the β³ coefficient of the master equation is sS₃ + (S₁, S₂) = 0.

Status: **[assumptions]**. (C1) and (C2) are taken from the superconformal literature. I know of no paper that
writes the BV action of the 5D superconformal calculus, so step (ii) in particular is standard practice applied
to a case where it has not been written out.

Note that D, the scalar of the Weyl multiplet, is a Lagrange multiplier in $S_0^{\rm off}$ and stops being one at order β
(hep-th/0611329, eq. (3.9)). This is covered by (C2): D and the vector-multiplet scalar form a pair whose joint
β⁰ operator is invertible with a local inverse.

### 2.2 The mechanism, checked exactly (script 04)

A zero-dimensional model with two supercharges, fields (x, ψ₁, ψ₂), auxiliary F, constant commuting ghosts,
$Q_a x = \psi_a$, $Q_a \psi_b = \epsilon_{ab} F$, $Q_a F = 0$, a cubic superpotential and the invariant deformation
$F^4/4 + F^2\,(F k' + k''\psi_1\psi_2)$. All arithmetic is exact.

| Check | Result |
|----------------------------------------|------------------------------------------------------------|
| $(S^{\rm off}, S^{\rm off})$, order by order in β | 0; $S^{\rm off}$ is linear in β and in antifields |
| F eliminated through β³ | residual of ∂S/∂F: 0; F₀…F₃ have 3, 19, 62, 146 monomials |
| on-shell S₀ | quadratic in antifields (open algebra) |
| on-shell S₁, S₂, S₃ | 31, 89, 194 monomials; the series does not terminate |
| master equation, β⁰ … β³ | 0 at each order |
| (S₁, S₁) | nonzero (72 monomials); (S₁, S₁) + 2sS₂ = 0 |
| O = (S₁, S₂) | nonzero (170 monomials); O + sS₃ = 0 |
| second off-shell invariant at order β² | H₂ ≠ 0, sH₂ = 0, (S₁, H₂) ≠ 0, (S₁, H₂) + s(S₃′ − S₃) = 0 |

This is the structure the Proposition claims for 5D: a nonzero obstruction cochain that is exact, with the
primitive supplied by the auxiliary field. The model has no gauge fields, no compensators and no spacetime, so
it checks signs and logic, not five-dimensional supergravity.

### 2.3 Caveats

**(a) hep-th/0611329 gives only bosonic terms.** Confirmed. Its introduction says "we explicitly determine only
the purely bosonic terms"; the construction (their §3.2, with the composite linear multiplet built from the Weyl
multiplet and the density formula (2.21)) defines the fermionic terms implicitly. arXiv:2311.00679 now gives the
component form of all three curvature-squared invariants "including all fermions". The existence argument needs
only existence. A port needs the explicit terms, and they are available. I did not check either paper at the
level of signs.

**(b) The compensator sector.** hep-th/0611329 uses a hypermultiplet compensator (their §2.4). A hypermultiplet
closes off shell only with additional structure (a central charge), and I did not check how that paper treats
closure. arXiv:1306.1540 (Sec. 6.1) and arXiv:2311.00679 use the standard Weyl multiplet with a vector and a
linear multiplet as compensators, with finitely many components and off-shell closure. The linear multiplet
contains a divergence-free vector. In a BV treatment it is either kept as a constrained field or solved by a
three-form potential with a reducible gauge symmetry. Either way the minimal sector grows by fields that are not
in the project's fixed free data and have to be removed by (ii) and (iii) of §2.1. This is routine and unwritten
**[not done]**.

**(c) Field redefinitions and the choice of branch.** The Proposition gives exactness of (S₁, S₂) for the S₂ that
auxiliary elimination produces. If a port constructs S₂ independently, by solving sS₂ = −½(S₁, S₁), it obtains
S₂ + H₂ with some closed H₂, and its obstruction cochain differs by (S₁, H₂). The auxiliary-field theorem
(hep-th/9405109, introduction, item (v): "invariance of H(s|d) under the introduction of auxiliary fields")
guarantees that every on-shell H₂ has a lift to the off-shell BV complex. It does not guarantee that the lift is
a strict invariant of the tensor calculus; it may need antifield terms, that is, a deformation of the off-shell
transformation rules. For such an H₂ the argument says nothing. I do not know whether weight-four invariants of
this kind exist in 5D minimal supergravity **[not done]**. The clean formulation of the control is therefore
the five-dimensional version of Theorem 4.6 of paper 3: O₅ ∈ im s + D₅, with D₅ the span of brackets of
separately closed deformations of weights 2 and 4. That statement does not depend on the choice of S₂.

**(d) Do off-shell and on-shell BV cohomology agree?** As local BV cohomologies, yes, under (C2), by the theorem
just cited **[assumptions]**. That is not the property that makes the obstruction vanish. The cohomology group
H¹ at weight six may be nonzero in both formulations. What the off-shell formulation supplies is a representative
of the deformation whose self-bracket vanishes identically. This sharpens §5.2 of the toy report. The acyclicity
proved there concerns the strict complex of antifield-independent functionals under linearly realized rigid
supersymmetry; it is the right complex for loop breakings in that setting because they are antifield independent.
With local supersymmetry the transformations are nonlinear, loop breakings depend on antifields, and no
acyclicity statement follows from the existence of auxiliary fields alone. This matters for §3.5.

**(e) The category.** Auxiliary fields acquire derivative terms at order β and are eliminated perturbatively.
That discards the additional modes with masses of order $\beta^{-1/2}$, as the formal power series in β of the project
does. By §1.1 the free data are unchanged. Whether the resulting S₂ and S₃ satisfy every standing assumption of
the order-three paper (jet orders, covariance class, translation-relative complex) I cannot check without it
**[not done]**.

### 2.4 The counterpart of the eleven-dimensional detector

In 11D the mechanism of Theorem 4.1 of paper 3 is: on a maximal isotropic five-plane, a residue of the
ten-particle Ward identity compares the known five-by-seven sewing P with the attachment DT of the classical
cubic to an unknown nine-particle tensor T, and a functional a annihilates im D with a(P) ≠ 0.

Five-dimensional ingredients:

* *Plane.* Maximal isotropic subspaces of C⁵ have dimension 2. L₂ ⊕ L₂* is a nondegenerate four-plane with one
  normal direction, the counterpart of H₁₀ = L₅ ⊕ L₅* **[computed exact, script 05 (B)]**.
* *Valence.* S₁ starts at valence 3, so (S₁, S₁) and S₂ start at valence 4 and O₅ at valence 3 + 4 − 2 = 5:
  four physical fields and a supersymmetry ghost. The same arithmetic in 11D gives 4, 6 and 8, which is the
  "seven physical fields" of Proposition 6.1 of paper 3. The 11D detector sits three slots above that minimum.
  By analogy the 5D detector would use between four and seven physical fields plus the ghost
  **[heuristic]**. The actual number requires the 5D analogue of the arity ceiling and
  of the lowest-valence analysis of §6 of paper 3 **[not done]**.
* *Seed.* The characteristic vertex is cubic. On the plane it is nonzero only if a polarization supplies the
  normal direction: with the normal component of the vector polarization removed the vertex vanishes
  **[computed exact, script 05 (C)]**.
* *Prediction.* a(P₅) = 0 for every a in Ann(im D₅), on the off-shell-born branch, or for every a that also
  annihilates D₅.

What computing it takes: (1) the on-shell BV action of 5D minimal supergravity to quartic order including
four-fermion and antifield-quadratic terms; (2) S₁ on shell with fermions and modified transformation rules to
the sewing valence; (3) S₂ on the same branch to its sewing valence, which is the expensive input; (4) the
spaces of T and of polarization tests on L₂, the map D₅ and its annihilator, by exact linear algebra.

*Power.* The test is informative only if Ann(im D₅) ≠ 0 at the chosen valence. If im D₅ is everything, every P
passes. The dimension of this annihilator is the first number a port must produce, before any sewing. I cannot
estimate it.

*A stronger alternative.* Because the primitive exists constructively, the control can be a certificate
instead of a null detector read: compute S₃ at lowest valence by auxiliary elimination and verify
sS₃ + (S₁, S₂) = 0 there. This tests the bracket, the sewing conventions and the signs of the machinery against
an independent construction.

---

## 3. The two-loop side (T3)

### 3.1 What is measured

Â₂ at weight six is the pure two-loop breaking of 5D minimal supergravity (§1.3). Power counting: the overall
degree of divergence of an L-loop gravity graph in D dimensions is (D − 2)L + 2, here 8 at two loops, which is a
local term with eight derivatives, weight six. One-loop subgraphs have no logarithmic pole in odd dimension, so
the two-loop poles are overall poles with local coefficients, as in 11D.

### 3.2 Overall poles exist graph by graph

In the normalization of paper 3 (measure $d^dk/\pi^{d/2}$ per loop, $d = D - 2\epsilon$, $R_D$ for $a + b + c = D$, $\rho_D = R_D/2$
the coefficient of $1/\epsilon$), script 01 gives for D = 5 **[computed exact]**:

| indices (a, b, c) | ρ₅ |
|---|---|
| (3, 1, 1) | −π/6 |
| (2, 2, 1) | π/3 |

For the measure $d^dk/(2\pi)^d$ divide by $(4\pi)^5$. The same script reproduces π/124740 for the marked (4,4,4) read at
D = 11 quoted in paper 3, the sunset pole 1/(64π²ε) of the toy report at D = 3, and the marker identity of
Theorem 5.8 of paper 3 on 2600 index triples (odd D up to 31) and 27965 (up to 69). The marked five-dimensional
reads (2/5)ρ₅(a − 1, b, c) for a + b + c = 6 take the values −π/15, 2π/15 and 0 (log of script 01).

So the product "evanescent numerator × overall pole" has nonzero poles to meet in 5D. Whether the supergravity
numerators produce a nonzero sum is the measurement itself **[not done]**.

### 3.3 Verification of the literature items

| Claim in the brief | What I found | Status |
|------------------------|----------------------------------------------------|------------------------|
| Pure gravity diverges at two loops in D = 5 (R⁴ counterterm) | Stated in the conclusions of arXiv:2312.17219 ("divergent in five dimensions due to an allowed R⁴ counterterm"), with references to the four-dimensional two-loop computations of Goroff–Sagnotti and van de Ven. I did not trace a primary five-dimensional computation. | confirmed as a statement in the literature; primary source not traced |
| Half-maximal supergravity is two-loop finite in D = 5 | arXiv:1209.2472 (four and five points, D < 6); arXiv:1703.08927 (the cancellation is not manifest in the integrand and appears after integration); arXiv:1706.09381, §5.3, which "confirms that the UV divergence is absent in D = 5 dimensions". | confirmed |
| Fewer supersymmetries: open | arXiv:2312.17219 poses it as a question, for 0 < N < 4 in four-dimensional counting, in its conclusions. I found no two-loop computation for eight supercharges in D = 5. | confirmed as open, to the extent of my search |

arXiv:2312.17219 is "Two-loop N = 1 SYM amplitudes via SUSY decomposition and massive spinor-helicity"; it is a
gauge-theory paper and the statements above are outlook remarks, not results of that paper.

### 3.4 Does finiteness of the amplitude matter?

No, in neither direction **[heuristic, with a computed precedent]**.

* The pole of the amplitude is the sum over graphs of physical numerators against the scalar poles. The
  breaking is a sum of evanescent numerators against the same poles, in graphs with one insertion of the
  regularized master variation. Vanishing of the first sum does not imply vanishing of the second. In both toy
  models the physical two-loop pole of the detector vanished and the finite breaking did not (toy report, §3
  and §4).
* For half-maximal supergravity the cancellation is known to be invisible in the integrand (arXiv:1703.08927).
  A cancellation of that kind cannot be used graph by graph.
* Conversely, a divergence does not imply an anomaly: its counterterm can be invariant, as in Proposition 5.1 of
  paper 3 for the four-point 11D pole.
* What finiteness would change is bookkeeping. If the two-loop amplitude with eight supercharges is finite, B₆
  contains no forced R⁴-type counterterm. If it diverges, the 5D rehearsal also needs the analogue of
  Proposition 5.1: the pole must complete to an invariant, which is plausible given the off-shell calculus but
  is a separate item **[not done]**.

### 3.5 Ward-preserving prescriptions, and the expected class

I know of no prescription for which preservation of the supergravity Slavnov identity at two loops in D = 5 is
established. Three candidates:

1. *Integer-dimensional (Siegel) reduction on the off-shell multiplets.* Fields and spin algebra stay
   five-dimensional, loop momenta are continued. Formally symmetric. Its known weakness is the rank threshold
   of §6.3 of the toy report, and 5D weight six is above that threshold (§4.4). So this prescription is exactly
   the case where the heuristic of the toy report is put to a test; it is not a known symmetric scheme.

2. *Higher-derivative regularization built from off-shell invariants, with odd-dimensional continuation for the
   one-loop remainder* **[heuristic]**. An off-shell invariant with 2 + 2n derivatives added to the action
   makes every graph with L ≥ 2 superficially convergent when 5L − (2 + 2n)(L − 1) < 0 at L = 2, that is for
   n ≥ 5 (twelve derivatives). One-loop subgraphs keep degree five; in odd dimension their continuation has no
   pole. At fixed regulator scale there is then no pole for an evanescent factor to meet, the regulated theory
   is symmetric, and its divergences in the regulator scale are invariant. If this can be carried out, [Â₂] = 0
   follows, and by Proposition 3.4 of paper 3 in every matched scheme. What is missing: off-shell invariants of
   that order have not been constructed (the known ones stop at four derivatives), and the gauge fixing of the
   superconformal symmetries with such terms has not been written. This argument uses the off-shell formulation
   essentially and has no eleven-dimensional counterpart.

3. *The prescription of paper 3 itself* (plane prescription with projected algebra and finite restoration).
   It breaks the identity by construction and restores it if the class is trivial. This is what the rehearsal
   would run.

Expected class: [Â₂] = 0 **[heuristic]**. Reasons, none of them a proof: candidate 2; the absence of descent-type
candidates in odd dimension; and remark (b) of §1.3, by which a nonzero [Â₂] would make pure 5D minimal
supergravity anomalous at two loops for every b on the off-shell branch. *Context:* the conditional M-theory
origin points the same way. By §2.3 (d), the existence of auxiliary fields does not by itself make the relevant
cohomology vanish, so I do not claim more than an expectation.

### 3.6 The trace obstruction is the same

With explicit 4×4 gamma matrices, γ¹γ²γ³γ⁴γ⁵ is a multiple of the unit matrix, the trace of five distinct gamma
matrices is 4 times that multiple times ε, and $\sum_f \gamma_f\, \gamma^{[n]} \gamma^f = (-1)^n (5 - 2n)\, \gamma^{[n]}$ for all n. For
anticommuting gamma matrices in d dimensions with a cyclic trace this gives $(d - 5)\,{\rm tr}\,\gamma^{[5]} = 0$, the 5D form
of Proposition 5.3 of paper 3, where the factor is (d − 11) **[computed exact, script 05 (A)]**. Every
five-dimensional supergravity vertex with an ε tensor, in particular A∧F∧F in S₀, feeds this trace. The rehearsal
therefore exercises the part of the pipeline that handles the volume form, which the three-dimensional toys also
did, now with gravitons and gravitini.

---

## 4. Is it discriminating? (T4)

### 4.1 Classical control: what a pass and a failure mean

*Pass* (the ported order-three machinery returns O₅ ∈ im s + D₅, with a nonzero annihilator space reported):
the machinery does not produce a spurious nonzero class on a theory where exactness is known by construction.
A spurious nonzero is exactly the failure mode relevant to Theorem I. Conventions shared between the 5D and 11D
code (signs of the bracket and of fermionic sewing, symmetry factors, treatment of ε, the residue step) are
tested to the extent that the code is shared. A pass says nothing about 11D beyond that. The pair "same code,
zero in 5D, nonzero in 11D" is stronger than either result alone.

*Failure* (a nonzero class in 5D), in decreasing order of prior plausibility:

1. an error in the port or in shared code;
2. the wrong branch: S₂ was not the off-shell-born one and the test did not quantify over H₂ (§2.3 (c));
3. the local category of the machinery is narrower than the one in which the five-dimensional primitive lives
   (§2.3 (e)). This would be the most consequential outcome, because it would be a known completion that the
   standing assumptions of the order-three paper exclude, and one would have to ask whether the same assumptions
   exclude a completion in 11D;
4. a gap in the off-shell construction (compensator sector, closure). Unlikely, and of interest for 5D
   supergravity in its own right.

Cases 1 and 2 are cheap to exclude with the constructive certificate of §2.4.

### 4.2 Two-loop rehearsal: what a pass and a failure mean

*Pass* (the pipeline of paper 3, run on pure 5D minimal supergravity, returns [Â₂] = 0 on a detector with
nonzero candidate space): the detector, the plane prescription, the integrand Ward identity and the comparison
premises run end to end on a supergravity with an ε-trace obstruction and above the rank threshold, and do not
manufacture a class. In 11D the hoped-for outcome of the same pipeline is a nonzero number, −b³ times a known
classical value. Without a null test, a nonzero number from the pipeline cannot be told apart from a systematic
error of the pipeline. The 5D run is that null test.

*Failure* (a nonzero class): an error in the pipeline or its premises, or a genuine two-loop supersymmetry
anomaly of 5D minimal supergravity. By §1.3 (b) the latter could not be cancelled on the off-shell branch. I
would treat a nonzero read as a pipeline fault until an independent prescription (candidate 1 or 2 of §3.5)
gives the same class.

### 4.3 The condition for either test to have power

Both tests are vacuous if the space in which the class could live is zero at the valences reached:

* classical: dim Ann(im D₅) at the sewing valence (§2.4);
* two-loop: the local ghost-number-one cohomology of 5D minimal supergravity at weight six, in the valence
  window of the detector. Proposition 6.1 of paper 3 found the analogous space empty for four, five and six
  fields in 11D. The 5D analogue is not known **[not done]**.

If the two-loop candidate space is zero, the rehearsal still tests regularity, the integrand Ward identity and
the explicit construction of the restoring counterterm, but not the detector read.

### 4.4 Position relative to the rank threshold

The counting of the brief carries over: six antisymmetrized slots, four independent external vectors at two
loops.

* *Formula* **[computed exact, script 02]**. The Gram determinant of two loop momenta and D − 1 external vectors
  factorizes (Schur complement), and the isotropic average gives the factor (d − D)(d − D + 1)/(d(d − 1)), which
  is −ε/3, −ε/10, −ε/55 at D = 3, 5, 11. Against the pole this leaves the finite local term
  $-\frac{2}{D(D-1)}\,\rho_D[G_2/\ldots]\;G_{D-1}(v)$.
* *Values at D = 5* **[computed exact]**: for denominators $x^a y^b z^c$ with (a, b, c) = (3,2,2), (3,3,1),
  (4,2,1), (5,1,1) the finite terms are −π/60, −π/40, +π/60, −π/240 times G₄(v). None vanishes.
* *Availability.* Four independent external vectors exist from three points on: two momenta and polarizations.
  On the isotropic plane the momenta span at most two dimensions and polarizations supply the rest. In the toys
  (D = 3) two external vectors were needed and the two-loop local sectors did not contain them. In 11D ten are
  needed and are available from four points on.
* *Local operators.* The number of independent complete contractions of n Weyl tensors **[computed exact as
  ranks over a prime field, script 03]**:

  | D | 4 | 5 | 6 | 7 | 8 |
  |---|---|---|---|---|---|
  | n = 3 (weight 4) | 1 | 1 | 2 | 2 | 2 |
  | n = 4 (weight 6) | 2 | 4 | 6 | 6 | 7 |

  In D = 5 one cubic and three quartic combinations vanish identically while existing in d dimensions. The
  purely gravitational part of the weight-six sector therefore contains evanescent operators, at exactly the
  order of β³ and of two loops.

Conclusion: 5D weight six is above the threshold in the sense of the scalar criterion. Whether the supergravity
numerators populate the Gram sector is **[not done]**; it is what step (ii) of §4.6 measures.

### 4.5 Variants that could return (b)

My judgment: none of the cheap siblings can. The reasoning is structural **[heuristic]**.

For the class equation to be satisfied nontrivially, [Â₂] = −b³[O] ≠ 0, a theory needs

1. a classical obstruction with no strict off-shell completion;
2. a parameter b that is a number. If b is the value of a scalar field, the classical cubic term and the pure
   two-loop term carry different charges under the corresponding scaling symmetry and must vanish separately;
3. either no descent-type anomaly (then (b) would be of the same unfamiliar kind as in 11D), or a descent-type
   anomaly (then (b) is the familiar Green–Schwarz mechanism).

| Variant | Sectors | Verdict |
|------------------------------|----------------|------------------------------------------------------|
| 5D minimal + A∧tr(R∧R) | (0,3), (2,0) | control: fails 1 |
| 5D minimal, branch with non-off-shell H₂ | (0,3), (2,0) | (b) would require [Â₂] ≠ 0 for the pure theory; then the off-shell branch is inconsistent. Logically possible, not expected. The rehearsal measures exactly this. |
| 5D half-maximal (16 supercharges) + R² | (0,3), (2,0) | fails 2: the gravity multiplet has a scalar and S₀ has an SO(1,1) symmetry under which A∧tr(R∧R) is charged (from memory, not verified). A second classical control of a different kind: no off-shell calculus with 16 supercharges; existence rests on an iterative construction. |
| 7D half-maximal + R² | (0,5), (2,0) | fails 2 in the same way; fifth order |
| 5D maximal + R⁴ | (0,1), (2,0) | no cubic obstruction to test |
| "truncation that removes auxiliaries" | — | ill-posed, see §7 |
| 6D (1,0) + Green–Schwarz term and modified Bianchi identity | (0,2), (1,0) | (b) established, of descent type, even dimension, one loop |

On the half-maximal case: for the ten-dimensional parent, hep-th/9210099 describes the supersymmetrization of the
Lorentz Chern–Simons term as "iterative invariance in the couplings α and β", carried through quartic order
without four-fermion terms. So classical existence through β³ is supported by a partial explicit construction and
not by a theorem. That makes it a real test of the classical machinery, with expected answer zero and with the
two-loop amplitude known to be finite (§3.3). It costs 48 states per leg instead of 16.

On the six-dimensional case: with both a term B∧tr(R∧R) and a Bianchi identity dH = β tr(R∧R), the classical
action has a Lorentz variation at order β² of descent type, a nonzero class known independently of any machinery,
cancelled by the one-loop anomaly of the chiral fields when the anomaly polynomial factorizes (which requires the
usual matter content). Off-shell curvature-squared invariants exist there as well (arXiv:1808.00459,
arXiv:1706.09330), so both an unobstructed and an obstructed branch are available in one theory. It is a positive
control for the logic "nonzero classical class, cancelled by a loop anomaly, fixing b", and a case where the
classical machinery should return a nonzero class that can be checked against descent. It does not exercise the
odd-dimensional two-loop mechanism.

Among theories with the (0,3), (2,0) arithmetic, 11D is the only one I see that is odd-dimensional, has no
scalar in the gravity multiplet and has no off-shell formulation. I do not see a cheaper model with the same
three properties. This is a statement about what I found.

### 4.6 The sharpest test

In order:

**(i) Classical certificate plus detector null.** Build S₂ and S₃ at lowest valence by auxiliary elimination
from arXiv:2311.00679 and verify sS₃ + (S₁, S₂) = 0 with the project's bracket. Then run the ported detector and
report dim Ann(im D₅) together with the reads. Outcome expected: zero, with certificate.

**(ii) Scheme-difference test at two loops.** On the same five-dimensional reads, evaluate the plane
prescription of paper 3 and integer-dimensional reduction. By Proposition 3.4 of paper 3 the difference of the
breakings, after matching, is a coboundary. By §6.3 of the toy report the difference should be supported on
numerators containing a rank-six antisymmetrizer with both loop momenta, with coefficients of the form of §4.4.
This is a quantitative prediction that can be checked without knowing [Â₂], and it tests the comparison premises
directly. It is also the first real test of the §6.3 heuristic above threshold.

**(iii) The null measurement of [Â₂]** for pure 5D minimal supergravity at the lowest valence with a nonzero
candidate space.

Step (ii) is the one I would call sharpest per unit cost: it has a definite predicted answer that is not simply
zero.

---

## 5. Computation and forecast (T5)

### 5.1 What was computed

| Script | Bears on | Content | Result |
|-------|----------|---------------------------------------------|--------------------------------------|
| 00 | T1, T5 | weight equation in several dimensions; state counts; size proxies | sectors as in §1.2; counts of paper 3 (2600, 27965, ten residues) reproduced |
| 01 | T3 | theta residues, closed form against quadrature; marker identity; D = 5 tables | all checks pass |
| 02 | T4 | Gram factorization, isotropic average, finite remainders | all checks pass |
| 03 | T4 | independent Weyl contractions in D = 3 … 9 | table of §4.4 |
| 04 | T2, T1 | BV model of auxiliary elimination and of the branch ambiguity | all checks pass |
| 05 | T2, T3 | 5D trace obstruction; isotropic planes; three-point seed | all checks pass |

All exact, except the quadrature cross-check in 01. Total run time about 45 seconds.

### 5.2 Forecast for a port

These are estimates by scaling of counts. They are not measurements of any algorithm, and I have not seen the
project's code.

Size comparison **[computed exact, script 00]**:

| | 11D | 5D minimal |
|----------------------------------------|--------------------|----------------------------------------|
| on-shell states per leg | 256 | 16 |
| field components (metric, form, gravitino) | 66, 165, 352 | 15, 5, 40 |
| gamma matrices | 32×32 | 4×4 |
| derivatives in the top density | 20 | 8 |
| physical fields at the detector | 10 | 4 to 7 (heuristic); proxies below at 5 and 7 |
| states to the power legs | 1.2×10²⁴ | 1.0×10⁶ to 2.7×10⁸ |
| ratio to 11D | 1 | 8.7×10⁻¹⁹ to 2.2×10⁻¹⁶ (9.1×10⁻¹³ if ten legs were needed) |
| placements of the derivatives on the legs | 1.0×10⁷ | 495 to 3003 |
| theta residue table (unordered index triples) | 10 | 2 |

**(i) Classical order-three computation.** Forecast: machine time is negligible next to the eleven-dimensional
computation that the project has already completed. The cost is the inputs, in this order of difficulty:
the on-shell BV action to quartic order (literature, moderate); S₁ with fermions and modified transformation
rules (from arXiv:2311.00679 by first-order elimination, or by the project's own Ward bootstrap at three to five
points); S₂ on the off-shell-born branch (second-order elimination; the largest single piece of algebra); the
five-dimensional arity ceiling and lowest-valence analysis. I estimate the effort as comparable to one of the
project's audited gates. I have no measured basis for a figure in worker-seconds.

**(ii) Two-loop detector pipeline.** Starting from the figure of 10¹⁵ worker-seconds in the brief and scaling by
the number of states to the power of the number of legs gives between 10⁻³ and 10³ worker-seconds. This ignores fixed overheads, the lower restorations at
orders t³ and t⁵, and the fact that paper 3 names the lower-order calibration, not the top graphs, as the
bottleneck. I would budget 10⁶ worker-seconds, about twelve core-days, which allows three orders of magnitude
above the upper scaling estimate. The conclusion that the 5D pipeline can run end to end is robust against an
error of that size; the figure itself is not reliable to better than a few orders of magnitude. The same
scaling for the half-maximal theory at seven legs gives a ratio of 4.9×10⁻¹³.

What would invalidate the forecast: a detection valence in 5D much higher than seven, or lower-calibration
blocks whose size is set by something other than states and derivative placements.

### 5.3 What an agent with access to the project's code needs

*Inputs and conventions to fix first.*

1. Signature, sign of ε, charge conjugation and symplectic-Majorana conventions, SU(2) index conventions;
   normalization of κ₅, of A, and of the A∧F∧F coefficient (§1.1). References for the two-derivative theory in
   superconformal form: hep-th/0104113 (Weyl multiplets), hep-th/0403045 (matter couplings and gauge fixing).
2. The BV form of S₀: ghosts for diffeomorphisms, local Lorentz, U(1), supersymmetry; antifield-quadratic term;
   four-fermion terms.
3. S₁: arXiv:2311.00679 for the complete off-shell invariant; hep-th/0611329, eqs. (3.9), (3.10), and
   arXiv:2201.04690 for bosonic on-shell cross-checks; arXiv:1306.1540, Sec. 6.1, for the compensator set-up.
   Definition of b through the coefficient of A∧tr(R∧R).
4. A decision on the branch: construct S₂ by elimination, or solve for S₂ and test modulo D₅.

*Modules.*

| Module | 5D version | Reuse |
|----------------------|--------------------------------------------------|----------------------------|
| spin algebra | Cl(5), 4×4, symplectic Majorana; $\gamma^{abcde} \propto \epsilon^{abcde}$ reduces the basis to 1, $\gamma^a$, $\gamma^{ab}$; Fierz identities | new, small |
| kinematics | isotropic L₂ in C⁵, H₄ = L₂ ⊕ L₂*, normal line; polarization bases for 5, 3, 8 states | new, small; script 05 has a minimal version |
| free BV data and contraction | graviton, vector, gravitino propagators and ghosts in the project's gauges | adapt |
| tree sewing and transfer | dimension-independent | reuse |
| classical detector | T-space, D₅, annihilator, exact linear algebra | reuse with new spaces |
| lowest-valence analysis | 5D arity ceiling; candidate space at weight six | new |
| theta residues | closed form and marker identity at D = 5 | script 01; reuse project tables |
| two-loop numerators | plane prescription on H₄; projected treatment of ε and of ${\rm tr}\,\gamma^{[5]}$ | adapt |
| lower restoration | orders t³ and t⁵ | adapt |
| integer-dimensional reduction for step (ii) | 5D algebra with d-dimensional loop momenta; Gram-sector bookkeeping | new; script 02 has the scalar formula |

*First three numbers to produce*, each cheap and each able to stop the programme: the dimension of the
weight-six candidate space at low valence; dim Ann(im D₅); and the sign-level agreement of the three-point seeds
with the on-shell action of arXiv:2201.04690.

---

## 6. Status of the statements

| # | Statement | Status |
|----|------------------------------------------------------|------------------------------------------|
| 1 | 3L + 2j = 6 has only (0,3), (2,0); weights 3 and 5 are one-loop | computed exact |
| 2 | bosonic densities respecting physical parity have even weight | proved |
| 3 | no purely fermionic invariant of weight 1 or 3 | not done |
| 4 | five-dimensional class equation | assumptions (Prop. 3.3 of paper 3 transcribed) |
| 5 | S₁ starts at valence 3; free data unchanged | proved (elementary); seed computed exact |
| 6 | one on-shell four-derivative invariant, three off shell | assumptions (literature) |
| 7 | [O₅] = 0 on the off-shell-born branch | assumptions (C1), (C2) |
| 8 | mechanism of 7, including branch changes by off-shell invariants | computed exact in a model |
| 9 | H₂ without strict off-shell origin: existence and effect | not done |
| 10 | off-shell and on-shell BV cohomology agree | assumptions (literature) |
| 11 | detector at four to seven physical fields; power of the detector | heuristic; not done |
| 12 | theta residues at D = 5; marker identity | computed exact |
| 13 | literature items on two-loop divergences | assumptions (literature); pure-gravity primary source not traced |
| 14 | amplitude finiteness does not decide the class | heuristic, with computed toy precedent |
| 15 | [Â₂] = 0 in 5D | heuristic |
| 16 | higher-derivative prescription preserves the identity | heuristic; the required invariants are not constructed |
| 17 | trace obstruction in D = 5 | computed exact |
| 18 | rank-threshold formula and D = 5 remainders | computed exact |
| 19 | evanescent Weyl invariants: 1 cubic, 3 quartic in D = 5 | computed exact (ranks over a prime field) |
| 20 | supergravity numerators populate the Gram sector | not done |
| 21 | no odd-dimensional sibling can return (b) | heuristic |
| 22 | SO(1,1) grading in half-maximal 5D | from memory, not verified |
| 23 | cost forecasts | estimate |

---

## 7. Items dropped or narrowed, and why

* **"A truncation that removes auxiliaries"** as a route to (b). Removing auxiliary fields through their field
  equations does not change the local BV cohomology or the class (§2.3 (d)). Setting them to zero by hand is not
  a consistent truncation once S₁ is present. Either way no new problem arises. Dropped.
* **"Is [O₅] = 0 guaranteed?"** The class depends on S₂. The question is well posed for a fixed branch, or in
  the form O₅ ∈ im s + D₅. I answered both readings (§2.1, §2.3 (c)).
* **Absolute normalization of each term.** Given up to the translation between the coefficient of
  hep-th/0611329 and the project's β (§1.3 (c)).
* **Cost in worker-seconds.** Only scaling estimates are possible without the code (§5.2).

---

## 8. Literature used

Read in the parts indicated; nothing was re-derived unless stated.

| Reference | Used for | Part read |
|------------------------|----------------------------------------------------|------------------------|
| hep-th/0611329 | Weyl² invariant, bosonic; eqs. (3.5), (3.9), (3.10); density formula (2.21); compensator §2.4 | introduction, §§2–3 |
| arXiv:1306.1540 | Gauss–Bonnet combination; standard Weyl multiplet with vector and linear compensators, Sec. 6.1 | abstract, Sec. 6 |
| arXiv:1410.8682 | superspace construction; Ricci-squared invariant | abstract |
| arXiv:2311.00679 | all curvature-squared invariants in components with fermions | abstract, introduction |
| arXiv:2201.04690 | one on-shell four-derivative invariant; on-shell bosonic action | abstract, introduction |
| arXiv:2603.21459 | uniqueness statement, Sec. C | search extract |
| arXiv:0812.3572 | two-derivative Lagrangian, eq. (3) | search extract |
| hep-th/0104113, hep-th/0403045 | 5D Weyl multiplets; matter couplings and gauge fixing | abstracts |
| hep-th/9405109 | invariance of the local BRST cohomology under auxiliary fields, introduction item (v) | abstract, introduction |
| arXiv:1209.2472 | half-maximal two-loop finiteness in D < 6 | abstract |
| arXiv:1703.08927 | cancellation not manifest in the integrand | abstract |
| arXiv:1706.09381 | §5.3, absence of the D = 5 divergence | §5 headings and §5.3 |
| arXiv:2312.17219 | remarks on D = 5 in the conclusions | conclusions |
| arXiv:1507.06118 | evanescent operators in gravity (background) | abstract |
| hep-th/9210099 | iterative supersymmetrization of the Lorentz Chern–Simons term | abstract, search extract |
| arXiv:1808.00459, arXiv:1706.09330 | off-shell curvature-squared invariants in 6D (1,0) | abstracts |

Without arXiv number: M. Henneaux, Phys. Lett. B 238 (1990) 299, for the reduction of the master equation under
elimination of auxiliary fields, cited from memory.

No uploaded copies were needed. Two would help a sign-level follow-up: arXiv:2311.00679 (to build S₁ and S₂) and
the order-three paper of the project (to state the five-dimensional detector with the same definitions).
