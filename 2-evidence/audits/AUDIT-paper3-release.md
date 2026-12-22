> Editorial note (release of 22 Nov 2026): copy of the audit report `work/audit-release/AUDIT-release.md` from the project workspace. Paths in the report are relative to the workspace, which `two-loop/phase3/` mirrors; paths beginning with `I8/` refer to the release. Absolute local paths and passages about private correspondence are replaced by relative paths or bracketed markers (see `two-loop/phase3/README.md`). The report text is otherwise unchanged. The auditor was a single AI agent; no human expert has reviewed the report.

# Release audit of the paper-3 draft

Release auditor (Claude, a fresh agent, no earlier work on the project), 22 November 2026, from 08:26Z. Brief: `work/paper3/BRIEF-audit-release.md`. Audited: `work/paper3/src/` (all `.tex`, `references.bib`, `main.pdf`, 78 pp., files dated 22 Nov 08:01) and `work/paper3/CLAIMS-additions.yaml`. Nothing outside `work/audit-release/` was written; the build checks ran in a scratch copy outside the connected folder. The public `I8/` folder was only read. No helper agents.

**Verification of this report.** All 25 Old/New pairs for `.tex` files (items 1–13 and 16–24) were applied by script to a scratch copy. Each Old string occurred exactly once. The result built cleanly with pdflatex + bibtex: no errors, no LaTeX or pdfTeX warnings, no undefined references or citations, no overfull boxes, 78 pages. Items 14–15 concern the YAML file and were not applied.

Line numbers below refer to the files as they are now in `src/` (the paragraph-per-line layout means one "line" can be a whole paragraph; every Old string was checked to occur exactly once in its file).

---

## 0. Verdict

**Ready after the listed corrections.**

Reasons:

- **Numbers.** Out of 31 spot-checks of load-bearing numbers against their primary sources (§2), all 31 agree. No wrong number was found.
- **Status labels.** These are sound almost everywhere.
  - The twisted route is labelled "in progress" in §9.5, the abstract, §1.2, §1.4 and status row 52. The draft says that nothing in it bears on cancellation, states π0–π3 as open, and calls a pass a necessary condition only.
  - The draft says that "formal" in §3.4 is not computed from any Feynman or QAP functional, and lists what that leaves out. It says that the O1 check narrows O1 and does not discharge it.
  - Cost figures are called forecasts. They are kept separate across cost models, and Route 3's CPU-hours are explicitly not compared with Route 1.
  - Conditional M-theory, IIA and string statements are consistently called "predictions, not evidence".
- **Corrections needed.** There are 15 required corrections, none of them structural:
  - **Build.** Two LaTeX "Double subscript" errors in Proposition 3.10, visible in the current PDF as "Â₂₂,₁". The writer's own build log has them too (`update5/src-new/main.log`). There is also the `hyp:M` destination warning. Both are fixed and tested (items 1–2).
  - **One statement qualified by later results.** "The Feynman rules for A need only its cubic order" (§9.5). The RSW action is non-polynomial and has a quartic vertex, and the π0 agent's stage-1 report (after the writer's cutoff) treats trivalence as a hypothesis of the graph application (item 3).
  - **One attribution needs to be explicit.** Wang–Williams' class requires kinetic operator ∂̄ + d. The RSW model has the extra term β∂_Ωμ, so it is outside the class as stated. The draft does mark the extension as heuristic but does not say this (item 4).
  - **Labels and wording.**
    - §10 item 12 lacks "in progress" (item 5).
    - The provenance dates the investigation "18–21 November", but the strategy round ran 21–22 November (item 6).
    - Three forecasts are phrased as "costs" (items 7–9).
    - The status vocabulary does not say "AI" where a reader looks up a result's status (item 10).
  - **Release hygiene.**
    - The draft says its paths are relative to a "private workspace" and points readers to `NOTES-for-Urs.md` (items 11, 12, 15).
    - Status row 52 cites agent B's whole folder. That folder and other cited evidence files [redacted: private correspondence] (item 13).
  - **Claim index.** Five single-agent claims carry the release status `verified`, which the release vocabulary reserves for a rebuild by a second AI agent (item 14).
- **Private material.** The draft has no private absolute paths, Windows user names, e-mail addresses, third-party PDFs or long verbatim excerpts.
- **The banner.** It still reads "Draft for internal review — not for circulation". This is a decision for Urs (§3, Q1), not an error.

---

## 1. Corrections

### 1.1 Required

**1. Build error: double subscript in Proposition 3.10** — `sec-equation.tex`, line 81 (two occurrences). *Required* (LaTeX error; the published formula reads Â₂₂,₁).
- Old: `let \(\A_{2,1}\) be the matched two-loop breaking`
- New: `let \(\widehat{\mathcal A}_{2,1}\) be the matched two-loop breaking`
- Old: `\(R_{24}=\A_{2,1}+(S_1,B_{18})+b^3C\)`
- New: `\(R_{24}=\widehat{\mathcal A}_{2,1}+(S_1,B_{18})+b^3C\)`
- Source:
  - `\A` is defined in `main.tex` as `\widehat{\mathcal A}_2`, so `\A_{2,1}` is a double subscript.
  - Log: `! Double subscript. l.81` (twice), in my build and in the writer's `update5/src-new/main.log`.
  - Agent A writes \(A_{2,1}\) (`RESPONSE-007.md`, "Order four").

**2. hyperref destination warning for `hyp:M`** — `sec-conditional.tex`, line 5. *Required* (the link "Hypotheses 8.1" points to a wrong, fixed destination in the PDF).
- Old: `\begin{hypothesis}[M-theory consistency at order \(\lP^{18}\)]\label{hyp:M}`
- New:
  ```
  \begin{hypothesis}[M-theory consistency at order \(\lP^{18}\)]\label{hyp:M}
  The following premises are assumed.
  ```
- Explanation: the hypothesis environment opens directly with `enumerate`. The amsthm run-in heading, which carries the hyperref anchor `theorem.8.1`, is then never set as a paragraph start, so the anchor is lost.
- Tested: with items 1 and 2 applied in a scratch copy, pdflatex reports no errors, no LaTeX warnings and no pdfTeX warnings, at 78 pages. A bare `\leavevmode` after the label works too.

**3. "Cubic order suffices" is stated beyond its support** — `sec-state.tex`, line 71 (§9.5, What is open). *Required* (overclaim; qualified by a later result).
- Old: `the Feynman rules for \(A\) need only its cubic order, \(\pi_3\) the full statement.`
- New: `agent B's Feynman rules for \(A\) use only the cubic vertices; that the quartic and higher vertices of the RSW action (it is non-polynomial in \(\nu\)) do not enter the ten-leg graphs in the chosen holomorphic gauge is a further hypothesis of this route, not checked; \(\pi_3\) needs the full statement.`
- Source:
  - Agent B gives "The Feynman rules of P1 need only the cubic order" without a label (`STRATEGY-REPORT.md`, π0 row).
  - RSW (2111.03049) eq. (7) contains \(\tfrac12\tfrac{1}{1-\nu}\mu^2\vee\partial\gamma\), hence a quartic \(\tfrac12\nu\mu^2\partial\gamma\) (checked in the arXiv PDF).
  - The π0 agent's stage-1 report (`work/twisted/pi0/outbox/REPORT-pi0-stage1.md`, §2, 07:53Z, after the writer's cutoff) says "Saturation/trivalence in the chosen holomorphic gauge is a hypothesis of the graph application".
- The π0 ALERT (07:52Z) concerns the π0 agent's own quartic transfer implementation, which the draft does not use. No other statement of the draft is contradicted by it.

**4. Wang–Williams applied without saying that the model is outside their class** — `sec-state.tex`, line 71. *Required* (misattribution risk).
- Old: `Finally, ultraviolet finiteness at two loops is a theorem for the Wang--Williams class \cite[Theorem~1.1]{WangWilliams2024}, but for this model it is proved at one loop only \cite[Theorem~1.4]{RSW2021}; that the ten-leg graphs lie in that class is agent B's reading (heuristic).`
- New: `Finally, ultraviolet finiteness is a theorem for the Wang--Williams class of topological--holomorphic theories with kinetic operator \(\bar\partial+d\) \cite[Theorem~1.1]{WangWilliams2024}. The RSW model is not in this class as stated, since its free action also contains \(\beta\,\partial_\Omega\mu\); for this model finiteness is proved at one loop only \cite[Theorem~1.4]{RSW2021}. Agent B argues that this term does not change the propagator, so that the ten-leg graphs with external \(\mu\) and \(\gamma\) are those of a theory in the class (heuristic); the Wang--Williams theorems are not applied to the RSW model here.`
- Source:
  - Agent B describes the class as kinetic ∂̄ + d with interactions at least cubic, and gives the heuristic argument about β∂_Ωμ (`outbox/RESPONSE-001.md`, lines 154–155).
  - RSW (7) contains \(\beta\wedge\partial_\Omega\mu\) (arXiv PDF).
  - The brief says the model lies outside the stated class.

**5. §10 item 12 lacks the "in progress" label** — `sec-remains.tex`, line 12. *Required* (label; the brief requires it for §10).
- Old: `\item \emph{The twisted route} (\S\ref{sec:twisted}). The approved stages S0b--S2`
- New: `\item \emph{The twisted route, in progress} (\S\ref{sec:twisted}). The approved stages S0b--S2`

**6. Wrong date range in the provenance** — `sec-provenance.tex`, line 3. *Required* (wrong date; inconsistent with the same paragraph and with §9.5).
- Old: `The investigation was run between 18 and 21 November 2026`
- New: `The investigation was run between 18 and 22 November 2026`
- Source: the same paragraph ("On 21–22 November two independent strategy agents …", "results … as they stood at about 07:30Z on 22 November").

**7. A forecast phrased as a cost (§7.9)** — `sec-tests.tex`, line 172. *Required* (prices are forecasts, never costs).
- Old: `and one lower reading of the limiting class costs about \(5\times10^9\) worker-seconds in the tariff model, which the measured subrow supports.`
- New: `and one lower reading of the limiting class is forecast at about \(5\times10^9\) worker-seconds in the tariff model, which the measured subrow supports.`
- Source: B21 (`REPORT-B-0021.md`), "revised forecast for the whole product 4,599,709,753 worker-s".

**8. The same in §9.3** — `sec-state.tex`, line 34. *Required.*
- Old: `and one lower reading of the limiting class costs about \(5\times10^9\) worker-seconds in the tariff model`
- New: `and one lower reading of the limiting class is forecast at about \(5\times10^9\) worker-seconds in the tariff model`

**9. The same in §9.5** — `sec-state.tex`, line 75. *Required.*
- Old: `the full vector costs about \(4\times10^8\) CPU-seconds per prime as measured`
- New: `the full vector is forecast at about \(4\times10^8\) CPU-seconds per prime from the measured kernel`
- Source: agent B `STRATEGY-REPORT.md` §4, "4.2×10⁸ CPU-seconds per prime without reductions", which is an extrapolation from one measured term. The arithmetic 11,796,480 × 262 × (0.139–0.173 s) gives 4.3–5.3×10⁸, so "about 4–5×10⁸" would also be accurate.

**10. AI provenance not identifiable in the status vocabulary** — `sec-intro.tex`, lines 36 and 39. *Required* (results produced by AI agents and not reviewed by humans must be identifiable as such where a reader looks up a result's status; at present this appears only in the provenance at the end and, partly, in the abstract).
- Line 36:
  - Old: `\item \stR: proved, released in the I8 archive with an independent audit report \cite{I8OrderThree,I8Overview}.`
  - New: `\item \stR: proved, released in the I8 archive with an independent audit report by an AI auditor agent \cite{I8OrderThree,I8Overview}.`
- Line 39:
  - Old: `\item \stL: produced by one agent (a loop worker, the theorist or a separate agent), with replay files but no independent check.`
  - New: `\item \stL: produced by one AI agent (a loop worker, the theorist or a separate agent), with replay files but no independent check.`
- Also add one sentence after the itemize (line 42, before "We reserve the word"): `All agents named in this paper (workers, theorists, strategy agents, auditors and writers) are AI agents; no result has been reviewed by human experts (see \emph{Provenance and status}).`
- Sources:
  - The release vocabulary `I8/2-evidence/CLAIMS.yaml` (`audited` means "rechecked by an independent AI auditor agent"; `human_review`).
  - `sec-provenance.tex`, line 7.

**11. Paths described as relative to a "private workspace"** — `sec-intro.tex`, line 43. *Required before release* (private material and paths that will not resolve).
- Old: `Paths in the last column are relative to the private workspace \ev{I8-workspace/} unless they start with \ev{I8/}.`
- New (after the mechanical path rewrite, Q2): `Paths in the last column are relative to the evidence archive \ev{2-evidence/} of the release unless stated otherwise.`
- If Urs releases before the rewrite, he should at least drop "private" and state where the cited files will be found.

**12. A pointer to the private notes for Urs** — `app-evidence.tex`, line 2. *Required before release.*
- Old: `Paths are relative to the private workspace \ev{I8-workspace/}, except those beginning with \ev{I8/}, which refer to the public release. Before release the cited workspace files must be copied into the evidence archive and the paths updated (see \ev{work/paper3/NOTES-for-Urs.md}).`
- New (after the rewrite): `Paths are relative to the evidence archive \ev{2-evidence/} of the release; paths beginning with \ev{I8/} refer to other parts of the public release.`
- Source: NOTES §4 (path mapping) is an internal instruction; `NOTES-for-Urs.md` is not part of the release.

**13. Whole-folder citation, and evidence files with private correspondence** — `sec-intro.tex`, line 102 (status row 52), and evidence packaging. *Required before release.*
- Old: `conditional on \(\pi_0\)--\(\pi_3\); not audited & \ev{work/strategy/agent-B/}\\`
- New: `conditional on \(\pi_0\)--\(\pi_3\); not audited & \ev{work/strategy/agent-B/STRATEGY-REPORT.md}; \ev{checks/}, \ev{night/}\\`
- Packaging: the draft cites agent B's `STRATEGY-REPORT.md`, `outbox/RESPONSE-001…007` and `inbox/FOLLOWUP-00n.md`, and agent A's folder. [redacted: private correspondence]:
  - [redacted: private correspondence]
  - [redacted: private correspondence]
  - [redacted: private correspondence]
  - [redacted: private correspondence]
  - [redacted: private correspondence]
  - [redacted: private correspondence]
  - [redacted: private correspondence]
  - [redacted: private correspondence]

  These lines must be redacted, or the files left out, when the evidence is copied.  The draft relies on `RESPONSE-007.md` only for the approval of S0b–S2, which `STATE.json` and `FOLLOWUP-007.md` (redacted) also document.
- Source: the brief, check 4; `grep` of `work/strategy/`.

**14. Single-agent claims labelled `verified`** — `CLAIMS-additions.yaml`, lines 372, 412, 492, 542, 552. *Required* (status overclaim under the release vocabulary, where `verified` means "key computations independently rebuilt by a second AI agent" and `proved` means "proved by the producing agent; independent audit pending").
- Old (each line): `    status: verified`
- New:

  | Line | Claim | New status |
  |---|---|---|
  | 372 | `T2-plane-two-loop-tests` | `proved` |
  | 412 | `T2-ck-b-adjoint` | `proved` |
  | 492 | `T2-order-four-screens` | `proved` |
  | 542 | `T2-twisted-detector-32` | `proved` |
  | 552 | `T2-twisted-premise-checks` | `derived` (ranks modulo primes with probabilistic deficiency, per its own note) or `proved` |

- Each of these notes says "Single agent" itself.
- Kept as `verified`:
  - `T2-detector-support` (B18 reproduced A20);
  - `T2-ck-b-square` (E6 reproduced C5/C6);
  - `T2-E0-orders` (audit reproduced the probes);
  - `T2-O1-strict-K-psi`. Agent A recomputed independently the coefficient that A5 produced. That counts as a second-agent rebuild, but the note should say so explicitly.
- Source: `I8/2-evidence/CLAIMS.yaml`, `status_vocabulary`; the header of `CLAIMS-additions.yaml` ("Format and status vocabulary as in CLAIMS.yaml").

**15. The claim index header describes a private workspace** — `CLAIMS-additions.yaml`, line 20. *Required at merge.*
- Old: `# Paths are relative to the private workspace I8-workspace/ (prefix "ws:") or to 2-evidence/ (no prefix).`
- New: replace every `ws:` path by its release path (Q2), and delete this line and lines 21–23 (pre-release instructions).

### 1.2 Suggested

**16. Abstract: name the producers** — `main.tex`, line 52. *Suggested.*
- Old: `Most results here are unaudited or audited only by one independent AI agent; their status is stated with each result.`
- New: `All results were obtained by AI agents under human direction; most are unaudited or audited only by one independent AI agent, none has been reviewed by human experts, and the status of each is stated with it.`

**17. Stale "two-track" description** — `sec-intro.tex`, line 19. *Suggested.* (Flagged earlier by writer sessions 4 and 5.)
- Old: `We report what a supervised two-track investigation, a theorist memo, independent audits and two independent checks obtained`
- New: `We report what a supervised investigation by AI agents (five worker tracks, two theorist agents, two strategy agents and a separate calibration agent), independent AI audits and two independent checks obtained`

**18. "What formal leaves out": two omissions from the source** — `sec-equation.tex`, line 78. *Suggested.*
- Old: `it supplies no nonlocal effective action, one-loop matching, forests, measure or higher-loop anomaly`
- New: `it supplies no nonlocal effective action, one-loop matching, forests, measure, unitarity cuts or higher-loop anomaly, and it is stated on one fixed ray \(\beta^3=b^3q\)`
- Source: agent A `RESPONSE-007.md`, Proposition (the list includes "unitarity cuts"); CLAIMS `T2-higher-order-witness` note ("fixed ray, no statement about varying b").

**19. Premises of the plane-route implication** — `sec-classical.tex`, line 141. *Suggested.*
- Old: `with its open premises (O1), (O3)--(O8),`
- New: `with its open premises (O1) and (O4)--(O8), and (O3) on the route through \(M\) (avoidable by comparing with \(A\)) and (O9) where complex kinematics are used,`
- Source: agent A `RESPONSE-001.md`, link 4 ("O3 is needed on the route through projected M and can be bypassed…"; "O9 licenses continuation to the complex kinematics when used").

**20. Conditions behind the overnight forecasts** — `sec-tests.tex`, line 170. *Suggested.*
- Old: `mainly by further Ward and angular restrictions of lower grades, shared lower periods and a compressed upper.`
- New: `mainly by further Ward and angular restrictions of lower grades (derived under the project's conditional normal-jet and first-contact premises), shared lower periods and a compressed upper.`
- Source: agent A `cost/SUMMARY.md`, mechanism ledger, row 1, and closing paragraph ("The forecasts use the project's conditional normal jets, horizontal sections, angular or first-contact reductions …").

**21. "Canonical" without its assumptions** — `sec-state.tex`, line 67. *Suggested.*
- Old: `So the twisted two-loop class is canonical, in line with the released absence of weight-nine deformations.`
- New: `So, under agent B's assumptions (the reduced complex computes the local cohomology and the regulator respects the gradings), the twisted two-loop class does not depend on a one-loop choice, in line with the released absence of weight-nine deformations.`
- Source: CLAIMS `T2-twisted-one-loop-gradings` note (assumptions of `RESPONSE-004.md` §1.4).

**22. HPR §2.2.4 has no conjecture environment** — `sec-state.tex`, line 71. *Suggested.*
- Old: `conjectured in \cite[\S2.2.4]{HPR2025}`
- New: `described there as conjectured in \cite[\S2.2.4]{HPR2025}`
- Source: arXiv PDF of 2506.02246, §2.2.4 "A first look at the minimal twist": "interactions were conjectured (and numerous consistency checks performed) in [RSW23]", in prose. The same section says "a geometric pure spinor construction of the interaction was given in [HS25]"; see Q6.

**23. How Karlsson's (4.11) uses b² = 0** — `sec-anomaly.tex`, line 122. *Suggested.*
- Old: `and Karlsson's (4.11) use \(b^2=0\).`
- New: `and Karlsson's (4.11) rest on \(b^2=0\) (Karlsson's through the one-\(D\)-per-\(b_j\) bound of the \(Q\)-equivalence argument in his \S3.1).`
- Source: arXiv PDF of 1412.5983. (4.11) relies on "at most one original D is provided by each b_j", which §3.1 derives from "the property of bb = 0".

**24. §10 item 12: list all open premises** — `sec-remains.tex`, line 12. *Suggested* (§9.5 lists π1 rest, π2 and UV finiteness; §10 names only π0 and π3).
- Old: `independently, \(\pi_0\) (Conjecture~0.1 of \cite{RSW2021}) and \(\pi_3\)`
- New: `independently, \(\pi_0\) (Conjecture~0.1 of \cite{RSW2021}), the rest of \(\pi_1\), \(\pi_2\), ultraviolet finiteness at two loops, and \(\pi_3\)`

---

## 2. Spot-check table

"Yes" means that the number in the draft equals the source value, or its stated rounding.

| # | Number | Location | Source | Agrees |
|---|---|---|---|---|
| 1 | μ = −2; 442368 = ½·96³ | Prop. 4.3 (`sec-classical` l.28–32) | `I8/2-evidence/two-loop/gateA/GATE-A2.md` ("μ=−2"); arithmetic | yes |
| 2 | 160875·442368 = 71165952000; 160875·950 ≡ 38 mod 1009 | l.34–36 | arithmetic (recomputed); 950 = a(P) mod 1009 also in agent B `fixture_exact_flint.out` | yes |
| 3 | 262 tests; 419 relative columns | §9.5 | agent B `checks/fixture_detector.out` ("B 262x419") | yes |
| 4 | rank 220 / 230 with the lifts | §9.5 (i), row 52 | `checks/fixture_exact_flint.out` | yes |
| 5 | annihilator dimension 32; all 32 basis rows nonzero on P | §9.5 (i) | same | yes |
| 6 | 31 proportionality conditions | §9.5 (i) | same ("rows vanishing on P: dimension 31") | yes |
| 7 | 430 = 419 + 11 | §9.5 | `fixture_detector.out` (C 42×11; 11 lifts) | yes |
| 8 | 67, 585, 497, 31 | §9.5 (iii) | `night/ward_seven_all.out` | yes |
| 9 | rank 1179 on 1180 | §9.5 (iii) | same | yes |
| 10 | 12 cubic vertices (and 13 edges) | §9.5 | agent B `NOTES.md` l.43 (V = 12, E = 13) | yes |
| 11 | 0.14–0.17 s per term, row, prime | §9.5 Cost | `checks/timing_moment_method.out` (0.139, 0.173 s) | yes |
| 12 | 11,796,480 terms; about 4×10⁸ CPU-s per prime | §9.5 Cost | agent B `STRATEGY-REPORT.md` l.90 and §4 (4.2×10⁸) | yes (arithmetic gives 4.3–5.3×10⁸; see item 9) |
| 13 | 206,194 matrix entries | §9.5 | agent B `outbox/RESPONSE-003.md` | yes |
| 14 | 121 of 121 (110 + 11) | §7.4, row 48 | agent A `outbox/RESPONSE-003.md` (table) | yes |
| 15 | 681/2 at (0,0) | §7.4 | agent A `RESPONSE-002.md` l.70 | yes |
| 16 | 1.798×10¹⁵ and 1.134×10¹⁵ | §7.9, row 49 | agent A `cost/SUMMARY.md` (1.79834, 1.13414) | yes |
| 17 | 24.0 %, 24.7 % | §7.9 | same (24.03 %, 24.65 %) | yes |
| 18 | baselines 2.367, 1.505 ×10¹⁵ | §7.9 | same (2.36730, 1.50526) | yes |
| 19 | 1.801, 1.137 ×10¹⁵ without the rank-four construction | §7.9 | same | yes |
| 20 | 98.3 %, 97.3 % | §7.9 | same | yes |
| 21 | 4,728 and 65,276; not priced | §7.9, row 49 | same; `cost/CLOSED.md` | yes |
| 22 | gap factors 1.8×10⁶ and 1.1×10⁶ | §7.9 | `SUMMARY.md` ("approximately 1.80 million and 1.13 million") | yes |
| 23 | 2,200,867 and 1,884,284 lower readings | §7.9 table | `SUMMARY.md`, Prices and support | yes |
| 24 | 2–4×10¹⁵ (before the overnight round) | abstract, §1.2, §7.9, §9, §10 | A22 4.18, Memo 88 2.37 (§7.9 table) | yes (4.18 rounded to 4) |
| 25 | 6,182,817 = 3,432,993 + 2,749,824 | §7.8, §9.3, §10 | `loop/two-loop-A/outbox/REPORT-A-0020.md` | yes |
| 26 | 1.23×10¹⁹ (A20) | §7.8, row 32 | `REPORT-A-0020.md` (1.2320×10¹⁹) | yes |
| 27 | B21: 5,694.65 s; factor 29.4; 4.60×10⁹ | §7.9 | `loop/two-loop-B/outbox/REPORT-B-0021.md` | yes |
| 28 | plane tests: D4 ambient 1290585977π/208274146860644865000; D5 1796910334π/301253676709147036875 | §7.4 | `loop/two-loop-D/outbox/REPORT-D-0004.md`, `-0005.md` | yes |
| 29 | CJS combination: ambient 262994679296π/2693200174922131875; plane value zero | §7.4 | `REPORT-D-0007.md` | yes |
| 30 | b² witnesses −1/16 (p² = 6), +1/16 (null), −75/32 (physical three-form) | §5.6(a) | `loop/two-loop-E/outbox/REPORT-E-0006.md` (verdict, table, "Proved on physical waves") | yes (−9/128 is in the source, not in the draft) |
| 31 | 1, 1, 3/10, 3/70, 1/280 = coefficients of sinh(tz)/t at t² = 6; 351/5 − 36/5 − 63 = 0 | §3.4 | agent A `RESPONSE-007.md`; arithmetic | yes |
| — | π/1995840 (row 38) | §5.3 | `work/theorist-ultra/MEMO-96.md` | yes (extra) |
| — | 7.7×10²⁹ = 4.46×10²¹ two-day allocations on 10³ cores | §10 item 5 | arithmetic | yes (extra) |

**Bibliography checks against the arXiv abstract pages (authors, titles).**
- **The six entries added in session 5 all agree:** RSW2021, HPR2025, WangWilliams2024, vanDoorn2021, AFP2011, BBG2024 ("J. Busse" is Jonathan Busse).
- **Of the session-4 entries, these five agree:** Karlsson2014, BerkovitsGuillen2017, Guillen2022, BenShaharGuillen2023, AisakaBerkovits2009.
- **Cederwall2009:** the authors and title agree. Its year is 2009 (first submitted 9 Dec 2009).

**Equation and theorem numbers quoted from papers.**
- **Confirmed by me:**
  - RSW Conjecture 0.1, Theorem 1.4 (one-loop finite and anomaly-free; higher loops not guaranteed for g ≠ 0) and eq. (7);
  - HPR §2.2.4;
  - Karlsson App. C, which has (C.1a), (C.1b), (C.3a), (C.3b) and no (C.2b). The draft's "after (C.1b) and through (C.3b)" is consistent with this. The check there is a partial check of bb = 0, as the draft says;
  - Karlsson (4.11);
  - CK §3.4.2 and footnote 20 use {b,b} = 0;
  - the CK "not performed the full calculation … b² = 0" sentence, which comes after (2.33);
  - the sentence after CK (3.13), "momentum cut-off limit Λ".
- **Confirmed by others, not by me:** HS §5.3.2, which the π0 agent read: it defers the transfer to the RSW presentation to a forthcoming HS25.
- **Not checked:** see §4.

**Attributions** (brief, item 3):
- Non-strict nilpotency is credited to BG 1703.05116 (abstract: "{b,b} = BRST-trivial") and Guillen 2212.13653 (abstract: "{b,b} = QΩ"). Yes, in `sec-anomaly` l.116 and row 41.
- CK and Karlsson are cited for what they print. Yes, with the nuance in item 23.
- The twisted model is credited to RSW, and Conjecture 0.1 is stated as a conjecture. Yes.
- HS and HPR: yes (item 22 is wording only).
- Wang–Williams: item 4.

---

## 3. Open questions for Urs (decisions, not errors)

1. **The banner.** The title page reads "Draft for internal review — not for circulation", and the PDF subject field ends "draft". This contradicts a public release. Options:
   - remove it;
   - replace it by e.g. "Preprint; most results unaudited, see Provenance and status";
   - keep it deliberately.
2. **The path rewrite.** NOTES §4 (19 Nov) maps only the tracks A and B, the strategy memo, the strategy audit, the six-particle check and G1. The draft also cites:
   - `loop/two-loop-C/`, `-D/` and `-E/`;
   - `work/strategy/agent-A/` and `agent-B/`;
   - `work/fable/` and `work/theorist-ultra/`;
   - `work/audit-premises/` and `work/audit-C-contour/`;
   - `work/audit-paper3-g2` … `g4b`;
   - `work/note9-check/`;
   - `loop/STEERING.md`.

   A complete table, and a decision whether to rewrite paths in the `.tex` or to ship the workspace tree under `2-evidence/two-loop/phase3/` with its relative paths, are needed before items 11, 12 and 15 can be applied.
3. **Evidence packaging beyond the draft.** These are not errors in the draft:
   - [redacted: private correspondence] (item 13);
   - [redacted: private correspondence]
   - the replays that import modules by absolute Windows paths (App. A says so; B4, B5, A10, A11);
   - two B4 matrices that are not in the project files.
4. **Your name in the claim index.** The paper says "the human author" throughout. `CLAIMS-additions.yaml` says "proposed for Urs" and "decision of Urs" about 40 times. Strip these at merge, or name the author consistently in both.
5. **Results after the writer's cutoff.** Apart from item 3, none of them contradicts the draft.
   - Agent B's S0b (`stages/PROGRESS-001.md`, 08:10Z) now reports that the second-order equation holds in the 3-, 5- and 7-form blocks, which the draft lists as an open part of π1. It also reports that its seven-leg tensor equals the released one (±1 by block).
   - The π0 ALERT concerns only the π0 agent's own quartic implementation.
   - Agent A's Hessian result (`RESPONSE-010.md`: nonconstant measure term in component CJS, constant on the holomorphic form/vector restriction) is consistent with "π3 open".

   Whether to update the draft is your call; the brief says not to ask for it.
6. **HS25.** HPR §2.2.4 states that "a geometric pure spinor construction of the interaction was given in [HS25]". The π0 agent found no public version (stage-1 report, literature search). If it appears, it bears directly on π0 and should be cited.
7. **The van Doorn citation.** `vanDoorn2021` (2102.07636) is a Lean formalization of Haar measure. Its §6 covers product measures and Fubini, which is presumably why agent A cites it for the one-normal mechanism. A standard measure-theory reference may serve readers better. The locators §6 and AFP (2.12)–(2.14) were not checked by the writer or by me.
8. **The `hyp:M` fix.** A lead sentence (item 2) or a bare `\leavevmode`. Both remove the warning.
9. **Length.** With every `.tex` correction of §1 applied (items 1–13 and 16–24), the draft still has 78 pages.

---

## 4. Scope: what was not checked

- **Read in full or in the relevant parts:**
  - main.tex (abstract);
  - §1 (all, including the status table);
  - §2;
  - §3.4;
  - §4.3, §4.4, §4.8;
  - §7.4 (O-premises, O1 paragraph, one-normal paragraph);
  - §7.9;
  - §9 (all);
  - §10;
  - App. A (first paragraphs, arithmetic);
  - the provenance;
  - references.bib.
- **Searched, not read line by line:** §5 (the credit, (a), (d) and (e) paragraphs of §5.6 read), §6, §8 (the M-theory hypothesis and "not evidence" passages read), App. B, C and D. These were checked only by keyword searches for overclaims ("confirm", "establish", "evidence", "cost", "bound") and for private material. They were audited in the G1–G4b waves and in the premises and C-contour audits; I did not re-audit them.
- **CLAIMS-additions.yaml:**
  - checked: parse (59 claims, 12 open items, no duplicate ids), the statuses of all claims, the 11 new claims and `open-twisted-route` in full, and the header;
  - not re-read: the older claims' statements.
- **Third-party locators not checked:**
  - BG (H.37)–(H.47);
  - 0903.3443 (3.32);
  - CK (2.26), (2.30), (3.2)–(3.7);
  - Michishita locators (the writer checked them);
  - WW Theorem 1.1 (only the abstract);
  - van Doorn §6;
  - AFP (2.12)–(2.14);
  - BBG locators;
  - 2305.19898 (4.30);
  - hep-th/0609012;
  - 1510.01667, 1412.5073, 0810.2685 (cited bare in §4.3/§4.8).
- **Not reproduced:** no computation of any agent was rerun. The spot-checks compare the draft with the agents' output files and reports, plus my own arithmetic.
- **Agent identities:** "Codex" for agent A and "Fable" for agent B were not independently verified (you confirmed them on 22 Nov).
