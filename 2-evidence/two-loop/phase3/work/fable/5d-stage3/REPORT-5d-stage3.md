# REPORT (stage 3) — The five-point Ward complex at degree 8

Answer to `BRIEF-5d-stage3.md` of 21 November 2026. Written without access to the project. All computations are in
`scripts/`, the logs in `outputs/`.

Notation and status labels as in `REPORT-5d-stage2.md`: **[computed exact]**, **[computed exact over $F_P$]**
(exact ranks over the prime field with P = 2147483629 at random rational kinematics, unchanged when the number of
points is doubled), **[proved]**, **[assumptions]**, **[heuristic]**, **[not done]**. Premises (M1) to (M4) are
those of §4.1 of the stage-2 report and are repeated in §1.

Everything here is about five dimensions: control and calibration material, not evidence about eleven dimensions.

---

## 0. Verdict

**F1. dim H¹ = 0 at five fields and degree 8**, within (M1)–(M3) **[computed exact over $F_P$]**.

| five fields | R-charge | dim C⁰ | dim C¹ | rank Q on C⁰ | rank Q on C¹ | H⁰ | H¹ |
|-------------|----------|--------|--------|--------------|--------------|----|----|
| degree 6, weight 4 | 0 | 8 | 122 | 8 | 114 | 0 | 0 |
| degree 6, weight 4 | 2 | 0 | 69 | 0 | 69 | 0 | 0 |
| degree 7, weight 5 | 0 | 54 | 822 | 54 | 768 | 0 | 0 |
| degree 7, weight 5 | 2 | 31 | 499 | 31 | 468 | 0 | 0 |
| **degree 8, weight 6** | **0** | **310** | **3246** | **310** | **2936** | **0** | **0** |
| degree 8, weight 6 | 2 | 131 | 1984 | 131 | 1853 | 0 | 0 |

* The candidate space with one supersymmetry ghost is zero at five fields. With stage 2 it is zero at three, four
  and five fields.
* H⁰ = 0 as well: there is no supersymmetric five-point contact of weight six.
* The image of the four-point freedom in H¹ is zero, because H¹ is zero. Each of the three supersymmetric quartic
  contacts of stage 2 extends to five fields, and the extension is unique.
* The controls came out as expected: zero at degrees 6 and 7, zero in the sector of R-charge 2.
* The degree-8 row was reproduced with a second seed, and the enumerated spaces do not depend on which momentum
  is eliminated in the generator list (§3).

**Stop rule.** It applies. I stopped after F1 and its controls.

**F2 was not carried out [not done].** Its outcome at five fields is already fixed by F1. The order-three source is
Q of a sum of exchange graphs, so it is Q-closed, and it is a polynomial tensor once the lower-order identities
hold. With H¹ = 0 every such tensor is exact. So the five-point part of S₃ exists, and with H⁰ = 0 it is unique for
each choice of the three four-point parameters. The control "the source is exact" would pass for any source. It
cannot fail at five fields, so it has no power there **[proved, given F1, (M1)–(M3) and the lower-order
identities at three and four fields]**.

**F3 was not settled.** A LaTeX-derived rendering of arXiv:2201.04690 confirms that I transcribed its formulas
correctly in stage 2. The difference in the relative Chern–Simons sign is therefore in the printed formulas, and
the paper states no convention that would decide it (§4). The project should keep using `three_point.json`.

**Two limits of the statement.**

1. *Valence.* Tensors of degree 8 exist up to eight fields: every leg carries at least two spinors. Six, seven and
   eight fields were not computed **[not done]**. "No candidate" is established at three, four and five fields.
2. *Model.* (M1)–(M3) as before: curvature-built tensors, rigid supersymmetry with constant ghosts, and the
   comparison with local BV cohomology assumed, not derived.

---

## 1. What was computed

**The complex.** $C^g(D)$: totally antisymmetric invariant polynomials in $(\lambda_i, z_i, \eta_i)$, i = 1, …, 5,
cubic in each $z_i$, of degree g in the supersymmetry ghosts and of spinor degree D. Q maps $C^g(D)$ to
$C^{g+1}(D+1)$. Degree 8 in momenta is D = 16 at ghost number zero. H⁰ is the space of supersymmetric local
five-point contacts, H¹ the space of Ward-closed tensors with one supersymmetry ghost modulo variations of
contacts.

**Premises (unchanged).**

* **(M1)** curvature-built tensors only. Structures with an undifferentiated potential are outside.
* **(M2)** rigid supersymmetry with constant ghosts. Other ghosts and antifield-dependent components are not
  classified.
* **(M3)** the comparison of this group with the local BV cohomology at ghost number one is assumed.
* **(M4)** the sector of R-charge 0 sees every representation of integer spin, so a vanishing result there is a
  vanishing result. The sector of R-charge 2 is a control.

**The five-leg generator list** (`onshelln.py`). All spinor indices are contracted by Ω, so a tensor is a
polynomial in chains between two ends, where an end is $u_i$, $\theta_i$ or a ghost. The interior of a chain is an
ordered product of distinct momenta. A momentum next to its own leg vanishes, and momentum conservation removes
one more. This leaves:

| chain | interiors at five points |
|-------------------------------|------------------------------------------------|
| between different legs | 4: none, one of two momenta, or both |
| $u_i$ to $u_i$, and $\theta_i$ to $u_i$ | 4: three pairs and one triple of three momenta |
| ghost to a leg | 8: all subsets of three momenta |

On a vector leg, the triple is the contraction of the ε tensor with four momenta and the polarization; it has no
four-point counterpart. Closed chains reduce to the five independent Mandelstam invariants, because the trace of
five momenta vanishes on four independent momenta. The list is a spanning set; linear relations are left to the
rank computations.

**Sizes at degree 8, R-neutral sector.** Monomials before antisymmetrization, and dimension after:

| space | eta-degree pattern | monomials | dimension |
|-------|--------------------|-----------|-----------|
| C⁰ | (0,0,1,2,2) | 708 | 81 |
| C⁰ | (0,1,1,1,2) | 6407 | 186 |
| C⁰ | (1,1,1,1,1) | 58960 | 43 |
| C¹, ghost ε₁ | (0,0,2,2,2) | 3300 | 94 |
| C¹, ghost ε₁ | (0,1,1,2,2) | 29098 | 959 |
| C¹, ghost ε₁ | (1,1,1,1,2) | 264292 | 570 |
| C¹, ghost ε₂ | (0,0,0,2,2) | 3300 | 94 |
| C¹, ghost ε₂ | (0,0,1,1,2) | 29098 | 959 |
| C¹, ghost ε₂ | (0,1,1,1,1) | 264292 | 570 |

**Three devices were needed for these sizes** (`wardn.py`). Each is checked in §3.

* *Orbit reduction.* Two monomials that differ by a relabelling of legs with equal eta-degree have the same
  antisymmetrization up to a sign. One representative per class is kept (264292 becomes 16055 for the largest
  pattern).
* *Block compression.* The representatives are combined into random block sums, each monomial in exactly one
  block. The number of blocks is kept at least 1.25 times the rank found.
* *Row sketches.* An evaluation matrix M is replaced by S·M with S random over $F_P$ and slightly more rows than M
  has columns. The rank is unchanged unless a nonzero polynomial of degree at most the rank vanishes on S. The
  probability of that is at most rank/P, about $10^{-6}$.

Ranks of matrices with thousands of columns use FLINT.

---

## 2. Reading of the result

* *At degrees 6, 7 and 8 the complex is exact at C⁰ and at C¹ in both sectors:* rank Q on C¹ equals dim C¹ minus
  dim C⁰ in all six rows.
* *Weight six, five fields, H¹ = 0.* Every Ward-closed tensor with one supersymmetry ghost and five fields is the
  variation of a contact. A read with one supersymmetry ghost has nothing to detect at five fields. With stage 2,
  the same holds at three and four fields.
* *Correction to a sentence of stage 2.* Its §4.3 said that the lowest valence at which the candidate space can be
  nonzero is five. It is now six or more.
* *Weight six, five fields, H⁰ = 0.* The quintic part of S₃ has no freedom of its own. The freedom of S₃ through
  five fields is the three parameters found at four fields.
* *The three quartic contacts.* For a quartic contact c, the variation of its exchange graphs with the classical
  cubic is a closed element of C¹ at five fields. Its class is the obstruction to continuing c to five fields. The
  class lies in H¹ = 0. So all three contacts continue. This is consistent with their being the start of
  invariants of the full theory at this order; it does not prove that they continue to all valences.
* *The classical control.* See F2 in §0. Existence of S₃ through five fields follows from the vanishing of the
  group, not from properties of the source. The 5D control therefore tests the bracket and sewing machinery only
  through the lower-order identities, where stage 2 found the same situation at four fields.

What this does **not** say: nothing about components with diffeomorphism, Lorentz or U(1) ghosts or antifields
(M2); nothing about Chern–Simons-type structures (M1); nothing about six to eight fields; nothing about eleven
dimensions.

---

## 3. Checks

All logs end with "ALL CHECKS PASSED".

| check | script, log | result |
|--------------------------------------------|---------------------------|---------------------------------------|
| fast evaluator against a slow Grassmann-algebra reference, 4 and 5 points, 9 pattern types | 59 | identical on all samples |
| modular matrix product used in the sketches | 59 | exact against integer arithmetic |
| the new code on four points, degrees 4 to 8 | 60, `60_ward_n4_*` | reproduces the stage-2 table, including H⁰ = 3 at degree 8 |
| homogeneity of every monomial list under rescaling of the spinors | 60, every run | holds |
| Q² = 0 on the bases | 60, every run | holds |
| Q(C⁰) inside the enumerated C¹ | 60, every run | holds |
| the bases stay independent on the common points | 60, every run | holds |
| ranks unchanged under doubling the points | 60, every run | degree 8: equal at 32 and 64 points |
| second seed at degree 8, R-neutral | 60, `..._seed11` | same dimensions and ranks; H⁰ = H¹ = 0 |
| orbit reduction: sampled pairs satisfy Sym(m') = ± Sym(m) | 60, every pattern | holds |
| orbit reduction against all monomials, degree 7 | 61, `..._D14` | same space, three patterns with ghost ε₁ |
| orbit reduction against all monomials, degree 8, including the pattern with 264292 monomials | 61, `..._D16_full` | same space, three patterns with ghost ε₁ |
| convention independence, degree 7, all nine patterns | 61, `..._D14` | same space for both eliminations |
| convention independence, degree 8, all nine patterns | 61, `..._D16` | same space for both eliminations |

*What the evaluations certify, and what they do not.* Independence of the basis elements and lower bounds on the
ranks of Q are certified by the evaluations, over $F_P$ and hence over the rationals. That the bases span the
whole spaces is established by saturation: the ranks stop growing when points are added. Given Q(C⁰) inside C¹ and
rank Q on C⁰ = dim C⁰, the rank of Q on C¹ cannot exceed dim C¹ − dim C⁰, and it reaches that value. So H¹ = 0 can
only fail if C¹ is larger than the enumerated space. The next two checks address that.

*Convention independence* is the check on the generator list itself. Momentum conservation is used to remove one
momentum from every chain. Removing the largest remaining label or the smallest gives two different lists of
monomials. If a reduction behind the list were wrong, or a generator were missing in one of them, the two lists
would in general span different spaces. They span the same space, pattern by pattern: rank A = rank B =
rank [A, B].

*Orbit reduction against all monomials.* Degree 8 is the first degree with chains of three interior momenta, so
the comparison is repeated there and not only at degree 7.

*What is not checked independently.* The first fundamental theorems are used as stated, not verified. I know no
independent count of five-point invariants at these degrees to compare with, unlike the four quartic Weyl
contractions at four points.

---

## 4. F3: the relative Chern–Simons sign of arXiv:2201.04690

I did not obtain the PDF. I read a LaTeX-derived HTML rendering of the paper, which keeps the formulas as LaTeX.

* It confirms the transcription used in stage 2. Eq. (1.7) has −(1/(12√3)) $\epsilon^{\mu\nu\rho\sigma\lambda}$ F F A.
  Eq. (2.39) has +(1/(2√3)) $\epsilon^{\mu\nu\rho\sigma\lambda}$ R R A next to +$I_{GB}$. Eq. (2.40) is
  c₁ = −2c₂ = 8c₄ = 2√3 c₅, c₃ = 0. The signature is (−,+,+,+,+).
* No convention for ε, for the Hodge star, or for the sign of the Riemann tensor is stated. The two-derivative
  action is also given in form language, eq. (2.33): −(1/(3√3)) F∧F∧A.
* Intermediate formulas carry the mixed term with either sign: eq. (2.10) has +1/(4√6), eq. (2.21) has −1/(2√6),
  with field redefinitions in between that I did not retrace.

So the difference is not a transcription artifact, and I could not trace it to a stated convention. **Not
settled.**

The convention-independent form of the difference: take one ε and one A for both terms and form

(coefficient of ε R R A / coefficient of Riem²) × (coefficient of ε F F A / coefficient of R).

Its magnitude is 1/72 in both sources. Its sign is + from supersymmetry of the three-point functions (script 21 of
stage 2) and from arXiv:2311.00679, and − in the formulas printed in arXiv:2201.04690. An orientation used for
the form-language action that differs from the one used for the component four-derivative terms would produce
exactly this **[heuristic]**.

---

## 5. Status of the statements

| statement | status |
|----------------------------------------------------|------------------------------------------|
| five-point H⁰ = H¹ = 0 at degrees 6, 7, 8, R-charge 0 and 2 | computed exact over $F_P$; premises (M1)–(M4) |
| image of the four-point freedom in H¹ at five fields is zero | follows from the line above |
| S₃ exists through five fields and is unique up to the three quartic parameters | proved, given the line above, (M1)–(M3) and the lower-order identities |
| the order-three source at five fields, explicitly (F2) | not done; not needed for the class |
| generator list at five legs is complete | reductions argued in `onshelln.py`; supported by convention independence and by Q(C⁰) inside C¹; first fundamental theorems assumed |
| six, seven, eight fields at degree 8 | not done |
| relative Chern–Simons sign of arXiv:2201.04690 (F3) | not settled; transcription confirmed |
| identification of H¹ with local BV cohomology | assumptions (M3) |

---

## 6. Files

| file | content |
|-------------------------------|----------------------------------------------------------|
| `scripts/onshelln.py` | generator list, monomials and vectorized evaluation at 4 and 5 points |
| `scripts/wardn.py` | antisymmetrized bases, orbit reduction, sketches, the complex |
| `scripts/59_validate_evaluator.py` | evaluator and matrix product against references |
| `scripts/60_ward_cohomology.py` | H⁰ and H¹ for given number of legs, degree, R-charge, seed |
| `scripts/61_span_checks.py` | convention independence; orbit reduction against all monomials |
| `scripts/lib5d.py`, `scripts/onshell4.py` | from stage 2: kinematics, Clifford algebra, points, the operator Q |
| `outputs/*.log`, `outputs/ward_*.json` | logs and the numbers of §0 |
| `run_all.sh` | replays everything; about 80 minutes on two cores |

No third-party material is included.
