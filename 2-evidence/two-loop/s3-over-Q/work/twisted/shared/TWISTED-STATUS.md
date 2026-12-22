# The twisted route: technical status on 23 November 2026

Written by strategy agent B for the controller (FOLLOWUP-021), 23 November 2026, 08:05Z to 08:20Z; the files of the other agents are cited in their state at 08:12Z. Paths are relative to `I8-workspace/work/` unless they begin with `I8/` (the public release, read only).

**Status labels.** *proved*: there is a written argument, and the person named has followed it. *checked*: a computation was run that could have failed. *reported*: taken from a file or a paper and not checked by the person named. *open*: not established. Every statement that depends on a value from M-theory or string theory says so; such statements are conditional predictions and are not evidence.

**What this file is.** A reference for what has been done on the twisted route and where each receipt is. It does not settle the sign of the target (§3.4) and it does not read any result of the running S3 computation: nobody has read one.

---

## 1. The question, the model, the detector

### 1.1 The question

The release (`I8/2-evidence/CLAIMS.yaml`) states that the C∧I₈/R⁴ deformation of eleven-dimensional supergravity has no local classical extension through third order in the deformation parameter, under four stated axioms (claim `O3-theorem-I`, audited). It states further that cancellation of this obstruction by a two-loop supersymmetry anomaly requires `[Â₂] = −b³ [O]` in local cohomology, in an admissible scheme with matched lower data (claim `T2-class-equation`, audited; numerical form `T2-cancellation-condition`, derived, conditional). The release does not compute the anomaly. *(reported: release)*

The twisted route asks the same question in the minimal twist of the theory, where the two-loop computation is finite and explicit. Its formulation, its detector and its premises are release claims as well: `T2-twisted-reformulation` (conditional) and `T2-twisted-detector-32` (proved). The first of these already says what §4.3 repeats: a pass would be a necessary condition only, and this formulation has no path to establishing cancellation.

### 1.2 The model

The minimal twist of eleven-dimensional supergravity on C⁵ × R is described by Raghavendran, Saberi and Williams (arXiv:2111.03049) as a theory with two main fields: a holomorphic vector field `μ` and a holomorphic one-form `γ`, each with Dolbeault and de Rham form degree. Two further fields implement the divergence condition on `μ` and the gauge symmetry of `γ`. Its interactions are two cubic terms, `μ²∂γ` (called BF here) and `γ∂γ∂γ` (called J or Chern–Simons here). Its symmetry algebra on flat space is the exceptional Lie superalgebra E(5,10): divergence-free vector fields (even) and closed two-forms (odd). *(reported: the paper; that this model is the twist of the full interacting theory is Conjecture 0.1 there)*

In this language:

- the first-order deformation is a five-leg cocycle `c₅` of E(5,10); its leading block, with one form and four vectors, is `γ ∧ c₄(∂∂μ)`, with `c₄` the fourth Chern form of the Jacobian of the vector field;
- the second-order term is a seven-leg cochain `c₇` with `δc₇ + ½(c₅,c₅) = 0`;
- the third-order source is the ten-leg cochain `(c₅,c₇)`; the classical obstruction is its class;
- the two-loop anomaly of the cubic theory is a ten-leg cochain `A`, given by theta graphs with twelve cubic vertices (seven BF, five J) and thirteen propagators.

### 1.3 The class equation and its premises

The condition studied is

    A + b³ P ∈ D(J)

on ten legs (nine forms, one vector). `P` is the third-order source, `D(J)` is the space of changes that are allowed (the image of the cubic differential on the admissible nine-leg cochains `J`), and `b` is the deformation parameter in the units of the twisted model. Four premises connect it to the physical question. They are the frame of everything below.

| | Premise | Status today |
|---|---|---|
| π0 | The twisted model, with its deformation, is the twist of the physical theory at the interacting level (Conjecture 0.1 of arXiv:2111.03049) | classical transfer *proved* in a flat formal setting through action valence 14 (π0 agent, §2.3); the physical comparison is *open* |
| π1 | The release's reduced model is the deformation problem of the twisted model | *checked* at first, second and third order on the release's own data (§2.1); the remaining parts are *reported* or *open* |
| π2 | The anomaly obeys the positivity conditions that define `J`, so that only changes in `D(J)` are allowed | *proved* conditionally for a normalized physical finite change (agent A, from the release's Gate A2); *open* for the whole physical comparison (§2.4) |
| π3 | The two-loop class is transported from the physical scheme to the twisted one | parts *proved* and *checked*; the link term is *open* (§2.4, §2.5) |

### 1.4 The detector

The release's fixture has 262 ten-leg tests. They share one set of momenta and differ in the polarizations of eight neutral forms; each test is a sum over eight configurations of a charged pair (two orientations times four values of an index).

- `M = D(J)` evaluated on the tests is a 262 × 430 matrix of rank 230 over Q (419 relative columns of rank 220, and 11 lifts). *(checked: agent B, exact arithmetic, `strategy/agent-B/outbox/RESPONSE-001.md`; again at the primes 1009 and 1013 by agent A, `strategy/agent-A/pi2/CERTIFICATE.md`; replayed by the auditor)*
- Its left kernel `N` has 32 rows. `N·P ≠ 0`. *(checked: same sources)*
- **Readout:** `N·A = c · N·P`. This is 31 conditions of proportionality and one number, `c`. In the units of the package `b³ = −c`.
- The count 430 of the nine-leg space is the release's audited count (claim `O3-upper-domain`). An independent count was not done: it is not feasible with agent B's method, and by the controller's decision the audited count is accepted. *(reported; `strategy/agent-B/outbox/RESPONSE-007a.md`, item 5; `strategy/agent-B/inbox/FOLLOWUP-009.md`)*

With the link term of §2.4 the readout that was pre-registered is `N·A_R − N·r(K₂,link) = c · N·P`.

---

## 2. The checks

### 2.1 The classical side and the detector (premise π1)

All by agent B unless stated. Receipts are in `strategy/agent-B/outbox/` and `strategy/agent-B/stages/`.

| Check | Result | Label | Receipt |
|---|---|---|---|
| the release's binary matrix against the E(5,10) bracket | equal on 206,194 entries, no difference | checked | `RESPONSE-003.md` |
| the release's coded unit quintic against `γ ∧ c₄(∂∂μ)` | ratio +1 on 40 of 40 cases; ratio −1/8 to `γ ∧ (p₁² − 4p₂)`; other candidates fail | checked | `RESPONSE-003.md`; `S0/s0_quintic.py`, tests T3, T3b |
| uniqueness of the first-order class at five legs | one class | checked | `RESPONSE-004.md` |
| one-loop ambiguity space of the twisted model | zero: by a computation modulo two primes, and independently by a symmetry argument. That the one-loop quantization is therefore unique rests on four assumptions listed there, two of them heuristic | checked (the dimension); conditional (the uniqueness) | `RESPONSE-004.md`, §1 |
| second order: dimensions of the positive seven-leg spaces (67, 585, 497, 31); one-dimensional solution space of the ten Ward equations (rank 1179 on 1180 coordinates); the equation `δc₇ + ½(c₅,c₅) = 0` in the blocks with 1, 3, 5, 7 forms | the counts are the release's; the equation holds in every block, nothing fitted in the blocks with 3, 5, 7 forms | checked | `RESPONSE-005.md` (counts), `RESPONSE-004.md` (block with one form), `RESPONSE-007a.md` (the other blocks) |
| the seven-leg tensor against the tensor stored in the release | equal on 4,500 of the release's evaluation points, absolute scale included | checked | `RESPONSE-007a.md` |
| **third-order source on all 262 rows**, both orientations of the charged pair, modulo 2147483629 | first orientation = −4 × released row, second = +4 ×, on 262 of 262 rows | checked | `RESPONSE-017.md`; `stages/pi1/` |
| the same, by the auditor | 8 random rows recomputed from scratch, tensors rebuilt: identical | checked (auditor) | `audit-twisted/AUDIT-twisted.md`, item 5 |
| the nine-leg space `J` (430 columns) | the release's count; not counted independently | reported | release, claim `O3-upper-domain`; `RESPONSE-007a.md`, item 5 |
| the release's reduction of the attachment to its charged-trace formula | replayed, not derived again | reported | `RESPONSE-003.md`, part 1; `RESPONSE-017.md` |
| equality of the third-order source and the released rows over Q | one prime only | open | — |
| that the reduced complex of E(5,10) cochains on Fourier modes computes the local cohomology of the twisted theory | — | open | `STRATEGY-REPORT.md` §2.2 |

**Consequence used by the readout:** the row functional (second orientation − first orientation)/8 applied to the third-order source gives the released `P`. For the anomaly the same functional is assumed; the readout tests both relative signs of the two orientations (32 hypotheses in all).

### 2.2 The two-loop computation

The anomaly on the tests is a sum over 967,680 canonical placements of the ten legs on theta graphs of five shapes, (1,6,6), (2,5,6), (3,4,6), (3,5,5), (4,4,5), with eight vertex patterns per placement. The weight of a labelled graph is `σ · (−1)^(n_B) · D · I[N]`: Wick sign, chart sign, a Jacobian, and the integral of the numerator.

| Check | Result | Label | Who, receipt |
|---|---|---|---|
| **the integral formula, blind**: integral, Jacobian, both signs and weight of one labelled graph of each shape, computed independently by agent B and the π0 agent, B's values committed by hash before the comparison | all five agree exactly modulo 67108859, with one common normalization. Scope, as the controller states it: the conventions (among them the factor 243 between the two Jacobians) were shared; the agreement on the chart sign is not independent, because B had adopted the π0 agent's chart sign; these cases do not test the relative sign of the shapes | checked | controller, `twisted/shared/theta-tests/COMPARISON.md` (two rounds); both commitments and all values verified by the auditor, who also regenerated each side's values from its own code |
| the sign rule under exchange of paths of different lengths | B's first rule changed sign in all 30 of the 90 exchanges that change the parity of `n_B`; the rule with the chart sign `(−1)^(n_B)` of the π0 agent is invariant in 90 of 90 | checked | B, `ALERT-sign-rule-path-exchange.md`; `stages/s2_path_exchange.out` |
| the Ward identity of the ten constant two-forms | holds, but already for the integrand and per placement; it tests Wick signs within a shape, the vertex tensors and the numerator code, and nothing between shapes | checked; an earlier claim of B that it "tests every open sign" was withdrawn | B, `RESPONSE-011.md`, `ALERT-ward-identity-is-local.md` |
| **the skeleton identity**: the first-order term of the anomaly on a linear vector field, summed over the insertions of the vector vertex on one nine-leg skeleton, vanishes; several shapes contribute nonzero parts that cancel; all five shapes are linked | 14 of 14 sums zero in the reproducible run; 0 of 14 without the chart sign, without the Wick sign, and with the insertions on one path negated; a wrong measure in one of the integration variables is not detected; 12 of 12 on the auditor's own data, every control failing | checked; B's first figure "16 of 16" rested on an output that cannot be reproduced and was withdrawn | B, `RESPONSE-014.md` with its corrections; auditor, item 2 |
| a proof of the skeleton identity | none | open | — |
| the compiled kernel against a direct evaluation of the same vertex tensors | 160 of 160 numerators | checked | B, package self-test, part 1; the run's own log `s3-run/SELFTEST.log` |
| the driver against an independent symbolic program | 160 + 60 configurations | checked | B, `stages/package/VALIDATION.txt` |
| independence of the presentation of a graph | 22 of 22 other presentations give the same signed result on all rows and both orientations | checked | B, package self-test, part 3; `s3-run/SELFTEST.log` |
| dry run of seven work units (five with placements, one per shape; two empty) through collection and readout | completed; the output is labelled partial and decides nothing | checked | B, `RESPONSE-012.md`, `stages/dryrun/` |
| **the relative sign of the BF vertex** in the package and in the classical sewing | the package's BF tensor is minus the classical BF cochain on the same ordered inputs (400 of 400; the opposite sign on 0 of 398); the J vertex is the same in both | proved and checked; this is an error of B from the first engine, found on 23 November by the π0 agent | B, `RESPONSE-020.md`; `twisted/shared/sign-check/B-BF.json` |
| the relative sign of the two orientations of the charged pair for the anomaly | assumed as for `P`; the readout tests both | open | — |
| the overall sign and normalization of the loop integral as it enters the class equation | from the π0 agent only. A separate calibration of the trace by the π0 agent was posted at 08:11Z today; nobody else has checked it | reported (§3.3) | `twisted/pi0/outbox/CONVENTIONS-units.md`, `RESPONSE-013.md`, `RESPONSE-016.md`, `REPORT-pi0-T.md` |
| ultraviolet finiteness of the model at two loops | a theorem for a class of models (arXiv:2407.08667); for this model proved at one loop (arXiv:2111.03049, Theorem 1.4) | reported; that the theorem covers this model at two loops is B's reading (heuristic) | `STRATEGY-REPORT.md` §3 |

**The package.** `strategy/agent-B/stages/package/`, version 1.0, frozen on 22 November at 12:24Z; SHA256 of its `SHA256SUMS`: `8515360d491d41927ed7b1f710fa219c81e91f1c36cb270dfe0bde88d0964983`. It is the version of the S3 run. Version 1.1 (`stages/package-v1.1/`, SHA256 of its `SHA256SUMS`: `26e975c8e5e2466269cc3ee8fb317ecae0f9538b95bd38d7619c5c07e2dce5c8`) is the same arithmetic at a second prime; at the first prime it reproduces two full work units of version 1.0. *(checked: B, `RESPONSE-019.md`)* Neither version changes the BF tensor: the sign of that vertex is a common factor of the whole vector `A` (every graph has seven BF vertices) and enters the target value, not the computation.

### 2.3 The classical transfer (premise π0)

By the π0 agent. Statement: `twisted/pi0/outbox/STATEMENT-pi0.md`; details: `REPORT-pi0-stage9.md` and the stages before it.

| Statement | Label | Verified by |
|---|---|---|
| In the flat formal component theory there is a local cyclic transfer to the normal form of the twisted model with the two calibrated cubics; local action cohomology through valence 14 has exactly the two cubic generators and no class at higher valence | proved (π0 agent) | auditor: proof followed and enumeration repeated, `AUDIT-twisted.md` item 3 |
| At two loops a nonzero flat heat form needs at least twelve vertices; with ten external legs this forces twelve cubic vertices, so higher vertices contribute zero to all 262 rows | proved (π0 agent), given the stated form of the propagator | auditor: followed, with that same condition |
| the signed correction from higher vertices on the fixture | 262 zeros, `S3-higher-only-rows.json` | checked (π0 agent) |
| the identification of the finite physical one-loop action, the marked products and the renormalized collision terms with those of B's prescription | open | stated as open by the π0 agent and by the auditor |
| the model on curved backgrounds; a comparison of interacting pure-spinor presentations | not claimed | — |

### 2.4 Which changes are allowed, and the quantum transfer (premises π2 and π3)

By agent A. The statements are cited, not derived again here. Main file: `strategy/agent-A/pi3/STATEMENT-twisted-class-equation.md` (read here in its state of 23 November, 08:05Z). It gives six hypotheses under which the readout is necessary and sufficient for cancellation on the quotient defined by the 262 tests, and the status of each; it dates these statuses 22 November. One figure in it is out of date: its hypothesis 6 counts 16 skeleton sums, and the reproducible figure is 14 (§2.2).

| Item | Statement of agent A | Label given by agent A | Receipt |
|---|---|---|---|
| rank certificate | on the 262 tests the quotient by the positive joint image has dimension 32; unrestricted, Ward-compatible and joint images all have rank 32 in it, at the primes 1009 and 1013, hence over Q; so exactness without the positivity condition allows changes in all 32 coordinates, and the ten Ward identities do not prevent this | checked; rebuilt identically by the auditor | `pi2/CERTIFICATE.md`, `pi2/REPORT-pi2.md` |
| positive physical lift | a normalized physical finite change with the regular tree restriction changes the vector by an element of `D(J)`: all 32 projections vanish | proved conditionally (on the release's Gate A2); open for the whole physical comparison | `pi2/REPORT-B2.md`, `pi3/REPORT-K2.md` |
| valence-ten matching | between admissible prescriptions with the same restored lower quantum data | proved; open for B's fixed prescription | `pi2/REPORT-valence10.md` |
| quantum transfer | proved for the induced Gaussian pushforward at positive heat scales and for a fixed-mean Legendre identity; checked for a one-loop physical cut, a marked metric contact and a primitive two-loop sunset (zero on all 262 rows) | proved / checked in the named parts; open for the lower prescription and the sum of renormalized marked collision forests | `pi3/REPORT-link.md`, `pi3/REPORT-forest.md`, `pi3/REPORT-nullchannel.md` |
| **the link term** | in general the test is `N·A_R − k = c·N·P` with `k = N·r(K₂,link)`; `k = 0` is not established | open | `pi3/STATEMENT-twisted-class-equation.md`, hypothesis 5 |
| **the link ledger** | an ordered list of every family of terms that could contribute to `k`, each with its status: closed with a signed zero on all 262 rows, closed with a projected zero, or still a candidate without an assigned coefficient | mixed; see the audit below | `pi3/SURVIVORS.md` (last changed 23 November, 08:07Z; sections 34 and 35 are of today), `outbox/RESPONSE-021.md` (the table of 22 November), `outbox/RESPONSE-024.md` (progress, 23 November, 08:05Z) |

Agent A's latest progress note (`outbox/RESPONSE-024.md`) names what remains. The direct source still open is the eleven-slot insertion `Q C³ψ⁷`, physical minus induced. Thirty-two covariant test structures of this type have a nonzero projected minor modulo 67108859, so gauge invariance and covariance alone exclude none of the 32 coordinates of the detector. The coefficients of these structures are auxiliary, and the value of the actual source is open. The note also enumerates further two-loop classes on the physical side; their projected vectors are not determined. *(reported: agent A)* So the ledger is not closed, and `k = 0` is not established.

### 2.5 The two audits

Both by independent auditors with no earlier work on the project.

**Audit of the twisted results** (`audit-twisted/AUDIT-twisted.md`, 22 November, 20:04Z to 21:45Z):

| Item | Verdict |
|---|---|
| 1a. target `c`: arithmetic and magnitude 72 | verified with corrections; the magnitude contains the M-theory value of the R⁴ coefficient, an external input |
| 1b. target `c`: the sign | **not verified** |
| 2. blind theta tests and skeleton identity | verified with corrections (minor) |
| 3. the π0 agent's classical transfer through valence 14 | verified |
| 4. agent A's statements on π2 and π3 | verified with corrections |
| 5. π1 on all 262 rows | verified with corrections (one nit) |

Eleven corrections. Those addressed to agent B (C6, C8, C11) are applied as dated sections in `RESPONSE-014.md`, `-016.md`, `-017.md`. The audit's open finding, the sign of `c`, started the sign checks of §3.4.

**Audit of the link ledger** (`audit-link/AUDIT-link.md`, 23 November, 07:10Z to 08:05Z; it audits the files as they were at 07:10Z):

| Item | Verdict |
|---|---|
| 1. null-channel theorem | verified with corrections (one nit) |
| 2. coherence and admissibility | verified with corrections |
| 3. survivor ledger | verified with corrections: 71 receipts replay identically, but every "zero on all rows" rests on an argument and no receipt evaluates the class itself on the 262 rows; six status labels are stronger than their support |
| 4. inputs from the π0 agent (two spot checks) | verified |
| 5. completeness | verified with corrections: the census counts are proved (622 families); one sector is missing from both ledger tables |

Twenty corrections. The 71 receipts of the ledger that it replayed and the seven programs of the null-channel report are identical to agent A's. The audit names as its most important open question whether the physical mixed product of source and gauge parameter is the coherent completion that agent A assumes (its hypothesis 7). In the other case the audit gives a definite nonzero projected vector (its `N·D`) that is independent of `N·P`; the theorem on matched schemes excludes it only as the total difference of two complete admissible prescriptions. *(reported: I have read the verdict table and this paragraph of the audit, not its body)*

---

## 3. The readout, its pre-registration, and what enters `c`

### 3.1 The pre-registered reading

Written by the controller before any result was read. All four hashes below were recomputed for this file and match.

| File (`twisted/shared/`) | Time and state of S3, as stated in the file | SHA256 | Content |
|---|---|---|---|
| `PREREGISTRATION-S3.md` | 22 Nov, 16:15Z, S3 at 2% | `36b41dee9c86ef8a156221fa4b79656842fa85b52316fded663f0e761b375184` | the readout; proportionality as the test that is independent of units and signs; target `c = −72` as conditional; how each outcome is read |
| `…-ADDENDUM-01.md` | 22 Nov, 22:10Z, S3 at 11% | `494c1b693e909f2fc516d44e16b287a3ebd0cbdea69376f405daa69966f47dba` | after the first audit: the sign of `c` is not settled; 72 uses an external M-theory input; B's magnitude was derived again but not blind |
| `…-ADDENDUM-02.md` | 22 Nov, 23:10Z, S3 at 13% | `8f5dbc40ec84baada676042c00b94edf876402e86afac70c221533f14175cb0a` | sign resolved in favour of −72 after the comparison of `sign(K₅·U)` |
| `…-ADDENDUM-03.md` | 23 Nov, 07:35Z, S3 at 29% | `71d7833ab7a33a52fd6b4efa42e09f5cc407a5b552be1c935a4b93ceb550660e` | **the sign is reopened**; Addendum 02's conclusion is withdrawn; a pass with `|c| = 72` is read as "form and size match", with the sign undetermined |

The readings of the original, which stand: a pass of the 31 conditions for one of the 32 sign hypotheses is the result that does not depend on conventions. A pass with the target value means that the anomaly has the form and the size needed for cancellation on this quotient, conditional on the items of §3.3. A pass with another `c` means proportionality with another coefficient: cancellation fails, or a unit or the link correction is missing. A failure for all hypotheses excludes cancellation on this quotient under agent A's hypotheses, and excludes nothing without them.

### 3.2 The program of the readout

`readout.py` of the package: left kernel of `M` by elimination modulo the prime, the 32 hypotheses (16 assignments of relative signs to the five shapes, times the two relative signs of the orientations), and for each the number of conditions satisfied. An overall sign of `A` changes the sign of `c` and cannot be seen by the conditions. Tested on planted data. *(checked: B, `RESPONSE-012.md`)* Agent A's `pi3/k2_readout.py` subtracts a correction vector before the same readout. *(reported)*

### 3.3 What enters the value of `c`

`c` is fixed by the scaling law of the model. If the physical action is `G · BF + U · J + K₅ · c₅` on the tensors of the classical computation, with inverse pairing `w`, then *(proved, elementary: B, `stages/BTW-CHECK-B.md` §3 and `RESPONSE-020.md` §2)*

    classical side:  (K₅³ U⁴ w / G⁵) · N·P        loop side:  ħ² · 𝒯 · G_loop⁷ · U⁵ · w¹³ · N·A

where `G_loop` is the coefficient of the physical BF term on the tensor used in the loop, and `𝒯` is the constant between the package's sum and the two-loop anomaly for unit coefficients. The sum of the two sides vanishes on the detector exactly when `N·A = c · N·P` with

    c = − K₅³ / (ħ² 𝒯 G⁵ G_loop⁷ U w¹²)

With `G_loop = −G` (§2.2) this is `c = K₅³/(ħ² 𝒯 G¹² U w¹²)`, so that `sign(c) = sign(K₅·U) · sign(𝒯)`.

Only two combinations of the couplings are invariant under rescaling of the fields, `b_tw = K₅/(G³w²)` and `ħ_eff² = ħ²G³Uw⁶`, and in them `c = b_tw³/(𝒯 ħ_eff²)`. The three agents write the single couplings in different units (for example `U = +1` on B's literal tensors, `U = −1/8` in the four-creator units of Gate A2, `U = +1/8` on the π0 agent's positive local `J`); only invariant statements such as `sign(K₅·U)` and `|b_tw|` are compared between them.

| Ingredient | Value | Label | Source |
|---|---|---|---|
| magnitudes of the couplings: `|b_tw| = 32|βκ|`, loop parameter `ħ/8` | from the release's Gate A2 (`g₀ = −1/8`, `k = κ/4`, `ξ = 2`) | checked by two derivations (π0 agent; B, not blind) | `twisted/pi0/outbox/CONVENTIONS-units.md`; `stages/BTW-CHECK-B.md`; audit item 1a |
| `sign(K₅·U) = −1` for `βκ > 0` | three determinations, two committed before reading the others | checked | `twisted/shared/sign-check/COMPARISON.md` |
| the relation `α = βκ/2`, hence `βκ > 0` for `α > 0`, and the convention `+CFF/6` | from the release's Gate A2 | reported | `I8/2-evidence/two-loop/gateA/GATE-A2.md` §7 |
| the relative sign of the BF tensor in the loop and in the sewing: `G_loop = −G` | −1 | checked (§2.2); three determinations | `sign-check/B-BF.json`, `pi0-sign.json`, `A-BF.json` |
| the constant `𝒯` of the loop integral: the factor `(2πi)⁻¹⁰/243 = −1/(248832 π¹⁰)` between the package and the analytic normalization, and the sign with which the anomaly enters | from the π0 agent; the factor 1/243 is cross-checked by the blind tests. The π0 agent's separate calibration of today (a one-loop anomaly computed in position space, a published anomaly in five complex dimensions, a contour computation for 1/243) gives the same value and states that its identification with the physical two-loop anomaly remains a matching condition | reported; open in part; the calibration of today is not checked by anyone else | `CONVENTIONS-units.md`, `RESPONSE-013.md`; audit §1.2; `RESPONSE-016.md`, `REPORT-pi0-T.md` (π0 agent, 08:11Z) |
| the conversion `ħ_str = 2κ₁₁²ħ`, which gives a factor 4 | as used by the π0 agent; the arithmetic was recomputed by the auditor | reported | `CONVENTIONS-units.md`; audit §1.1 |
| **the value of the R⁴ coefficient, `α = ℓ₁₁⁶/384`** (Chester, Pufu, Yin, arXiv:1804.00949, eqs. (1.1) to (1.3), through Gate A2 §9, eq. (17)) | **an external input from M-theory.** The number 72 is the value of `c` at which cancellation would occur at that value of `α`. It is a conditional prediction and not evidence | reported | audit §1.1, §1.4; Addendum 01 |
| the link correction `N·r(K₂,link)` | assumed zero in the target; not established | open | §2.4, §2.5 |
| the orientation of the charged pair for the anomaly | assumed as for `P` | open | §2.1 |

With these, `|c| = 72`. *(checked arithmetic: π0 agent, B, agent A, auditor; conditional on every row of the table)* In stripped units agent A has: classical multiplier `−1/(2²⁸·27)`, loop multiplier `+1/(2³¹·243)`, ratio 72 (`strategy/agent-A/outbox/RESPONSE-025.md`).

### 3.4 The sign of the target, as it stands

This file does not settle it. The sequence of facts:

1. **22 November, original pre-registration:** `c = −72`, from the π0 agent alone.
2. **22 November, first audit:** the sign is not verified; a route through the release's Gate A2 and B's dictionary gave `+72`.
3. **22 November, 22:43Z to 23:10Z:** agent A and agent B determined `sign(K₅·U) = −1` on B's tensors, each committed before reading the other; the π0 agent has the same. The `+72` route of the audit was traced to a wrong dictionary entry of B (the archived cubic equals B's `J`; B had compared determinants with different orders of rows). Addendum 02: `−72`.
4. **23 November, 07:06Z:** the π0 agent's committed check (`pi0-sign.json`; `twisted/pi0/outbox/RESPONSE-015.md`) agrees on `sign(K₅·U) = −1` but concludes `c = +72`: the BF tensor of the loop is minus the BF cochain of the classical sewing, so that the earlier conversion had the wrong BF coefficient at the seven loop vertices. Addendum 03 reopens the sign.
5. **23 November, 07:35Z:** agent B, who wrote both tensors, confirms the relative minus sign exactly and commits `B-BF.json` (`strategy/agent-B/outbox/RESPONSE-020.md`): `sign(c) = sign(K₅·U) · sign(𝒯) = −sign(𝒯)`, hence `+72` if `𝒯` is negative as the π0 agent states. B has not derived `𝒯`.
6. **23 November, 08:02Z:** agent A commits `A-BF.json`, sealed before reading B's answer but knowing the π0 agent's conclusion (`strategy/agent-A/outbox/RESPONSE-025.md`): it corrects its `−72` to a conditional `+72`. Like B, it finds that the package's BF tensor is the negative of the classical one on transverse inputs; it adds its own count of the Wick ordering at the seven BF vertices.
7. **23 November, 08:11Z:** the π0 agent posts a separate calibration of the trace, `𝒯_geom = (2πi)⁻¹⁰/243 < 0` (`twisted/pi0/outbox/RESPONSE-016.md`). It has not been compared or audited.

So at the time of writing the three committed files agree on a conditional `+72`, and the controller's comparison of them is still to come. The current pre-registered reading is Addendum 03: the sign is undetermined. The first audit's formula `sign(c) = −sign(K₅·U)` was written before the BF finding and does not contain it. What all three determinations have in common, and what nobody has checked independently of the π0 agent, is the sign of the loop constant `𝒯` and the orientation with which the anomaly enters the class equation.

---

## 4. What S3 decides, and the plan after it

### 4.1 The run

S3 is the full sum of §2.2 on all 262 tests at the prime 67108859, with package 1.0, on one notebook with nine workers, started on 22 November at 14:25Z. On 23 November at 08:09Z: 1,672 of 6,720 work units, 29.6% of the placements, no worker errors. Its rate was 4.48 placements per second since the start and 1.35 over the last six minutes, so the time left is between about 42 hours (at the average rate) and about 140 hours (at the last rate; the run's own estimate). *(reported: `s3-run/STATE.json`, `s3-run/RUN-LOG.md`)* No result of it has been read.

### 4.2 What it will decide

- **Whether `N·A` is proportional to `N·P`**, for one of the 32 sign hypotheses. This is the result that does not depend on units, signs or external inputs. A failure at the one prime is a failure over Q. *(proved, given the sums: B, `stages/POST-S3-PLAN.md`)*
- **The value of `c` modulo the prime**, if the conditions hold. One prime already gives the unique fraction of height at most 5792 in the residue class.
- **Whether the two orientations of the charged pair are opposite on the detector**, as they are for the classical source.

### 4.3 What it will not decide

- **Not the sign question of §3.4.** The run gives a number; which number means cancellation is decided by the conventions of §3.3.
- **Not the link term.** If `N·r(K₂,link)` is not zero, the comparison is with a corrected vector (§2.4).
- **Not the premises.** A pass is a necessary condition on the 262 tests, under π0 to π3. It is not a proof of cancellation; the detector sees these 262 evaluations and no other sector.
- **Not a statement over Q** beyond the chance arguments of §4.4.
- **Nothing about M-theory.** Agreement of `|c|` with 72 would say that the anomaly has the size needed at the M-theory value of the coefficient. It would not measure that coefficient and is not evidence for the physical claim by the rules of the project.

### 4.4 Characteristic zero

Plan: `strategy/agent-B/stages/CHAR0-PLAN.md` (B, `RESPONSE-019.md`).

- A pass of the 31 conditions at one prime, for one hypothesis, is an accident with a chance of about `p⁻³¹`, that is 10⁻²⁴³; there are 32 hypotheses. *(heuristic)*
- There is no cheap second-prime check: no subset of work units, placements or rows determines `N·A`, and a random combination of rows does not reduce the work. *(proved for subsets; measured for the combination)*
- One saving: if the first result shows that the two orientations are opposite on the detector, one orientation suffices at the second prime, at about half the cost (27 to 31 hours on the notebook instead of about 60). *(measured in B's workspace; forecast for the notebook)*
- With two primes, `c` is reconstructed as the unique fraction with numerator and denominator below 4.7 × 10⁷; the chance that an unrelated constant shows the target's residues at both primes is about 2 × 10⁻¹⁶. *(heuristic)* The target is an argument of the program and has no default.
- Two primes are not a proof over Q. A proof would need the vector `A` as rational numbers, about eight primes. *(forecast, rough)*

### 4.5 Before the readout

`strategy/agent-B/stages/POST-S3-PLAN.md`: integrity of the 6,720 unit files, the package version and its hash; recomputation of a sample of work units in another workspace; the readout; agent A's tool with the π0 agent's 262 zero rows as a check of that tool; then the comparison with the pre-registered reading.

---

## 5. Open items in one list

1. The sign of the loop constant `𝒯` and the orientation of the anomaly: one source (§3.3, §3.4).
2. The link term `N·r(K₂,link)`; the ledger is not closed, and the second audit asks whether the physical prescription is the coherent one (§2.4, §2.5).
3. The physical comparison in π0 beyond the classical transfer (§2.3).
4. The relative sign of the two orientations of the charged pair for the anomaly: assumed, tested by the readout (§2.1).
5. The nine-leg count 430 and the charged-trace reduction: the release's (§2.1).
6. The skeleton identity has no proof (§2.2).
7. Equality over Q of the classical source and the released rows, and of the readout: one prime so far (§2.1, §4.4).
8. The value 72 depends on the M-theory value of `α` (§3.3).

## 6. Where things are

| What | Where |
|---|---|
| agent B: report, notes, answers, programs | `strategy/agent-B/STRATEGY-REPORT.md` (revisions to R30), `NOTES.md`, `outbox/`, `stages/` |
| the packages | `strategy/agent-B/stages/package/` (1.0), `stages/package-v1.1/` (1.1) |
| π0 agent | `twisted/pi0/outbox/` (`STATEMENT-pi0.md`, `REPORT-pi0-stage1.md` to `-stage11.md`, `REPORT-pi0-T.md`, `CONVENTIONS-units.md`, `SIGNS-theta.md`, `RESPONSE-013.md`, `-015.md`, `-016.md`) |
| agent A | `strategy/agent-A/pi2/`, `pi3/` (`STATEMENT-twisted-class-equation.md`, `SURVIVORS.md`), `outbox/` (`RESPONSE-021.md`, `-023.md`, `-024.md`, `-025.md`) |
| shared, with commitments | `twisted/shared/theta-tests/`, `btw-check/`, `sign-check/`, the pre-registration and its addenda |
| audits | `audit-twisted/AUDIT-twisted.md`, `audit-link/AUDIT-link.md` |
| the run | `s3-run/STATE.json` |
| release (read only) | `I8/2-evidence/CLAIMS.yaml`, `I8/2-evidence/two-loop/gateA/GATE-A2.md` |
