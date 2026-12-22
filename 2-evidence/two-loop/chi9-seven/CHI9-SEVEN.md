> **Editorial note (release, 18 November 2026).** Report of the second χ₉ agent (brief: `../BRIEF-chi9-seven.md`), preserved as written except for one shortened path. Outcome (c″): after an eight-hour exact reconstruction, the seven-field membership problem J₇u + U₇h = a₇ remains undecided. The archived certificates were taken to prove existence of the needed regular Ward primitive but do not serialize it, and a global regular construction was not completed; the erratum below records that the single-Gram form of this existence statement is not proved. No error in the audited classical theorem was found. Only the report, its notes, handoffs and three small receipts are included here. The roughly 2 GB certificate and replay directory (53 replay checks, all passing) remains in the project's private workspace and is available on request. Editorial remark: the two weight-20 four-point seeds K₄(s²+t²+u²)³ and K₄(stu)² among the lower choices (§3) are the two linearized ∂¹²R⁴ invariants. These are also the structures of the two-loop counterterm (see `../LIT-PHASE2.md`).
>
> **Erratum (November 2026).** The statement in §5, "at most 2,234 forbidden coordinates and at most 1,472 remaining conditions under the archived extension hypotheses", is not proved. It relies on the archived single-Gram argument (output 20261108-163540Z), whose 403-column high-angular correction fails in two independent ways. First, the 258 symmetric columns (SYMMETRIC-CONTACT-BLOCK) have physical spinor degree 28, i.e. momentum weight 22 rather than 20; their 258-square determinant certifies weight-22 functions. Second, lower-label contacts cannot restore the high-angular parts of genuine hook contacts (exact pointwise certificate). The other rank certificates in notes/HIGH-ANGULAR-BLOCKS.md (126 alternating, 19 scalar, 340 hook, 418 quotient, 3 traces) remain valid as statements about the displayed functions, but their combination into 2,234 − 762 is not justified. The value 1,472 is not known to be false. The existence of a single-Gram primitive is unproved.

**Outcome (c″).** The seven-field membership problem `J7 u + U7 h = a7` is not decided. The archived single-Gram and fixed-six-plane certificates establish existence but do not serialize the regular primitive or the complete coefficient/jet maps. A substantial exact reconstruction has recovered the particular GX branch’s physical polar input, all eight sextic homogeneous directions, three marked-chart normal expansions, and the previously missing central physical coordinates. It has not completed the global regular Ward construction and common polynomial presentation needed to form the actual `a7`, full `J7`, and compatible `U7`. No rational solution or separator for the complete system, Ward/BV return, or detector quotient value is claimed. No error affecting the audited classical theorem was found.

This is a computational incompleteness report after a serious rebuild, not a proof of nonexistence or a claim that the mathematical source is underdetermined. Work remains in the requested `work/two-loop/chi9-seven/` folder. Public `I8/` was read only by this task. No helper agents or loop integrals were used.

## 1. The exact missing input

The remaining effective input can take either of two forms.

1. A common polynomial presentation of `M32`, `M20`, `Q32` and multiplication by `Delta`, with the actual coefficient vector `A32`, a check `Q A32 = Delta Z7`, and compatible lower-change columns. This makes CHI9 (14) an executable rational block system.
2. A global regular fixed-six-plane Ward completion, or a complete simultaneous principal-jet/contact system that constructs it, together with the common angular projections and the maps for all lower choices. This makes the forbidden-jet system executable.

Neither a collection of cut values nor an arbitrary Laurent finite part is such an input. The reconstructed charts have correct physical sewings but still have auxiliary principal parts after the valid partial correction. Their curve coefficients cannot be named `a7`. Their homogeneous variations cannot be named `U7` before applying the same global regularization and comparison maps.

`CONSTRUCTION-INTERFACE.md` specifies the required arrays and checks. `GLOBAL-LIFT-AUDIT.md` locates the missing chain-level interface in the archived existence proof: physical polar data must be sent to the homogeneous incidence cocycle, successive exact components lifted with their full differentials, and the result returned to polynomial Ward covariants. The final twelve central obstruction candidates in that proof are unrelated to the 55-dimensional physical component reconstructed here. A dimension count or a right inverse on one intermediate page does not perform this return.

## 2. What was rebuilt

| Object | Exact result | Scope |
|---|---|---|
| Determining GX system | 1,918 by 139, rank 131; particular and eight kernel vectors multiply back | Archived complete determining/extension comparison is retained |
| Sextic lower choices | Physical rank eight on three frames; parity acts as the identity | Sextic Ward ambiguity, not the full compatible lower space |
| Particular-branch polar input | All 21 pair and 35 triple cut pullbacks, including full factorized state dependence | Exact cut fixtures, not the uncomputed earlier lower-choice continuations or a regular off-cut amplitude |
| Outer sextic projection | 13-by-9 coefficient presentation; homogeneous rank six, augmented rank seven | Polynomial identity under the archived eligible-space comparison |
| Primitive and square projections | Two 28-by-9 presentations; homogeneous rank eight, augmented rank nine | 315 and 168 rational comparison rows, respectively |
| Complete physical sextic representation | Dimension 106; old projections see 51; central complement has dimension 55 | Representation rank, not cohomology |
| Central physical input | 55 probes plus 51 old coordinates give an invertible 106-by-106 map; 990 source/lower checks | Includes the physical exchange terms |
| Central projector | Rank-55 idempotent, commuting with all ten Sp4 generators | Symmetry-preserving physical decomposition |
| Marked charts | Outer, primitive-hook and square; all nine columns match two independent sewings each | 54 rational sewing comparisons |
| Common normal expansions | Three charts, 21 channels each, nine columns, five coefficients | Source, valid partial contact and remainder all retained |

The central physical decomposition is two scalar copies and the Sp4 partition types `(2,2)`, `(4,0)`, `(4,4)`, of dimensions 14, 35 and 55. The central quartic uses 19 raw level-four contact columns plus ten complementary triple-channel exchanges. Its homogeneous coefficient block has rank seven, with kernel `(0,0,0,1,-1,0,-1/2,1)` in the stored eight-column order. This relation is confined to that projection; it does not permit deleting a lower-choice column from `U7`.

The six summed principal reads (orders zero and one in each of the three charts) on the saved common curve form a 6-by-8 matrix of rank six. All six can be canceled simultaneously by sextic changes: `COMMON-PRINCIPAL-LOWER-RESTRICTION.json` stores a rational solution and a two-dimensional kernel, with multiplication back. This is only a restricted curve test. In particular, the nonzero principal remainders at the fixed GX choice do not prove an obstruction once lower choices are retained.

The source is kept in units of symbolic `lambda*c`. The seed `c` is not fixed to a special numerical value. The nested pure `lambda^3` contribution begins at eight fields and has not been inserted into the seven-field source.

The principal evidence is indexed in `CERTIFICATE-INDEX.json`. `CENTRAL-PRESENTATION.md`, `LOWER-CHOICES.md` and `REBUILD-LOG.md` explain the constructions and their imported geometric hypotheses.

## 3. Lower homogeneous choices remain coupled

The eight sextic directions are propagated through all 21 pair attachments and through the three marked charts in the same basis as the particular. Their polar-data rank is eight; this is not the rank of `U7`.

Earlier choices remain in

    L6 = { h_<7 : (D h_<7)_<7 = 0 }.

In a fixed transferred filtration the possible earlier terms obey

    D0 h4 = 0,
    D0 h5 + D1 h4 = 0,
    D0 h6 + D1 h5 + D2 h4 = 0,

and change the next source by `D1 h6 + D2 h5 + D3 h4`. The two quartic candidate seeds `K4(s^2+t^2+u^2)^3` and `K4(stu)^2` have exact evaluation determinant `-3200`. Their compatible continuations have not been constructed or normalized away. The newly added public first-order uniqueness statement is at weight eight and does not remove these weight-twenty candidates. No negative result here freezes the particular GX choice and treats that as the complete restoration problem.

## 4. Serious attempts at the missing regular construction

Several explicit constructions were attempted, rather than stopping at the absence of `A32`.

- Zero-polynomial-part Ward-line reconstructions were made permutation covariant and tested on auxiliary and conserved physical families. The outer read has an exact pole of order six where all physical masses and the relevant Gram determinant are units. This rejects that prescription as a regular lift.
- A direct off-cut outer extension has the expected physical residue but fails Ward shifts and a reference test. It was not used as a source jet.
- Marked-minor Ward charts were rebuilt over Q in three sourced sectors. Their physical sewings agree for the particular and all eight sextic variations. Their first five common normal coefficients are saved.
- The archived mixed-endpoint and same-leg alternating polynomial correction was implemented. It passes Ward and independent left/right frame controls. The particular leading and first remainders remain nonzero in every chart.
- A stronger same-leg tensor seemed to remove the leading pole in aligned frames. It fails independent chiral covariance, including after the complete Bose sum. The exact invariant projection is the archived alternating tensor. The candidate and its unfinished continuations are marked rejected; this failure concerns our construction, not the audited theorem.
- The partial outer correction was tested while retaining all eight sextic changes on 16 tester probes. Its homogeneous rank is six and augmented rank seven. A rational separator is stored and multiplied back, but it annihilates only this restricted ansatz. It omits the rest of the contact image and earlier compatible changes, and is not a seven-field or detector witness.
- The missing central physical coordinates were reconstructed, and the global central incidence proof was revisited to identify the chain maps needed for a coefficient-level completion.

The original full Q(t) hook reconstruction failed computationally: one run exhausted a FLINT allocation and the other accumulated very large intermediate rational functions. A bounded exact Laurent rebuild was then implemented, with explicit absolute precision. Controls cover 480 rational arithmetic operations, 102,384 conformal-covariant entries, complete 4,900-state constant tensors, two full synthetic-pole projections, 10,768 native/generic and 11,210 integer/generic varying-series coefficient comparisons, and 720 cache round trips. A compiled variable-geometry checkpoint is retained. The integer-series evaluation completed the variable-geometry child and selected-pair hook projection; its certificate is `INTEGER-BOUNDED-SOURCE-HOOK-RF-HOOK-P4.json`. The first nonzero computed Laurent coefficient is at order -7, giving a pole in this auxiliary selected-pair prescription. These are auxiliary-prescription diagnostics. They neither construct the globally regular a7 and compatible U7 nor give a separator for the full seven-field image or a detector quotient value.

The simultaneous reconstruction route remains concrete. Write a marked chart as `P32/V^2`, keep a polynomial Ward contact `H32` as an unknown, and impose `j0(H32)=j0(P32)`, `j1(H32)=j1(P32)`. If `d=P32-H32` and `V(t)=v1*t+v2*t^2+v3*t^3+...`, the regular coefficients needed next are

    f0 = d2/v1^2,
    f1 = d3/v1^2 - 2*v2*d2/v1^3,
    f2 = d4/v1^2 - 2*v2*d3/v1^3
         + (3*v2^2/v1^4 - 2*v3/v1^3)*d2.

Here H32 is a fixed-six-plane contact; it is not automatically an eleven-dimensional element of K32 in CHI9 (13). These coefficients are linear in the unknown contact coefficients. What is still absent is the complete global contact-module jet map, its common angular projections, and the central seven-field completion. Subtracting `d0+d1*t` as a one-variable expression does not construct a polynomial Ward contact.

## 5. Contact bounds and Delta injectivity

The preliminary high-angular correction blocks were rebuilt with rational nonzero determinants: 258 symmetric, 126 alternating and 19 scalar directions. These 403 directions belong to the preliminary single-Gram correction and must not be added again to the remaining contact bound.

The leading image bound is rebuilt as `340+418+3=761`. The hook contribution uses an exact 339-square minor and an additional nonzero read of its omitted-column relation, giving a triangular 340-square minor. The quotient contribution has a nonzero 418-square minor equal to 247 modulo 1009 on 112 fresh integral flags. This proves a lower bound over Q; it is not an upper-rank argument. The three trace directions follow from the exact 129-square block and the scoped Cartan/trace comparison. Together with the nonzero positive-jet direction, the retained bound is 762.

Thus the previous estimate is unchanged: at most 2,234 forbidden coordinates and at most 1,472 remaining conditions under the archived extension hypotheses. The full matrix `J7` and its inhomogeneous source have not been assembled. `HIGH-ANGULAR-BLOCKS.md` records the exact minors and the modular implication.

`TORSION-CHECK.md` establishes injectivity of multiplication by `Delta` in the specified generated Euler/gauge-Ward coefficient module, using the archived ordinary polynomial Euler comparison. Its ingredients are an integral null-momentum shell, local freeness on the nonsoft open, and absence of a submodule supported only on the soft locus. A conserving seven-null-momentum fixture has `Delta=-4`. The same argument permits the constant rigid-ghost spectator. This removes the extra Delta-torsion issue in that scope; it does not prove Ward exactness or replace a local BV return.

## 6. Detector quotient and next decisive calculation

The required target remains

    im(E) / (E D C0_local),

with total BV valence at most ten and all the negative-charge, gauge/soft and insertion/Wess-Zumino observations of CHI9 section 3. None of the polar or restricted-ansatz covectors in this directory has been transported to that quotient. There is no automatic pushforward from a seven-field cokernel dual to the detector dual.

A completed seven-field solution must be returned locally and propagated by its full interacting D-image before forming the eight-field residual. A genuine seven-field separator must annihilate the complete contact and lower-choice image, after which its observation image still has to be computed. The 430-dimensional upper-kernel certificate applies to already joint, positive tensors and does not kill arbitrary lower residuals. `OBSERVATION-MAP.md` retains these distinctions and the coupled later equations.

The next restart should use the 106-coordinate physical presentation and the saved common jets. Build one of the two complete interfaces in section 1, keeping the regularizing contact and all lower variables together. Produce either a coefficient solution with multiplication back or a separator for the entire image. The source assembly and the detector return are separate unfinished steps, not hidden assumptions in the rank bounds.

## 7. Replay, provenance and runtime

The final exact replay passed all 53 registered checks with no missing certificate in 204.76 seconds; `REPLAY-RECEIPT.json` records the results. Final authentication checked 1,035 declared imports and 161 additional exact archive copies, with zero changed original inputs and zero private imported-data differences. The public comparison found 862 current files, 125 additions, 0 removals and 9 modified existing files relative to the initial snapshot. The used order-three paper, code, seven-field provenance and existing two-loop inputs were unchanged.

The full certificate directory is the private project workspace (`I8-workspace/work/two-loop/chi9-seven/`, about 2 GB, not included in this release). On this machine, `RUN-REPLAY.ps1` selects the verified Python 3.12.14 executable and runs both checks. Equivalently, from this research folder with that Python and assertions enabled, run:

    python -X utf8 -B SAFE-RUN.py REPLAY-CHI9-SEVEN.py --output work/replay-check.json
    python -X utf8 -B SAFE-RUN.py VERIFY-DELIVERY.py

The first command checks rational multiplication-back identities, minors, projection inverses, Lie actions, common jets and the scoped failed-ansatz certificates. It reads authenticated cached evaluations; the named rebuild scripts regenerate those evaluations. It does not replace the imported geometric extension/completeness theorems by finite sampling. The second command checks the final artifact hashes. The mutable `work/replay-check.json` receipt is excluded from the integrity manifest; the delivered `REPLAY-RECEIPT.json` is included. Runtime dependencies include python-flint 0.9.0 and NumPy; versions and native-library hashes are recorded in RUNTIME-DEPENDENCIES.json. The replay rejects optimized Python runs that disable assertions.

The public classical core reached all 430 successful rational annihilation checks, with its signed source hash recorded in `CLASSICAL-CORE.log`. The process subsequently encountered a Windows scratch-directory cleanup lock. That operational cleanup error changed no mathematical check and is not a theorem error.

`INPUT-HASHES.json` authenticates original and private imported inputs. `MANIFEST.json` authenticates the report, scripts, certificates and cached rows. The public tree changed concurrently; the task did not write it. Initial and later snapshots and classified differences are retained. The used order-three paper, code and seven-field provenance inputs were unchanged at the recorded comparison; final details are in `PUBLIC-FINAL-CHECK.json`.

Work ran from 2026-11-17 19:33:21 UTC through 2026-11-18 03:33:57 UTC, approximately 8.01 hours. Handoffs at two, four, six and eight hours are retained in `handoffs/`, each with a Strategy reflection. The final handoff is `20261118T033357Z-eight-hours.md`. `SESSION-RUNTIME.json` records the interval. All task-owned diagnostic jobs have completed or been stopped with their status recorded; no background calculation is left as an implicit certificate.
