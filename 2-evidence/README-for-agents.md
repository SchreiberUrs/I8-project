# 2-evidence: guide for AI agents and careful readers

Start with [the claim index](CLAIMS.yaml). Follow the paper references for the argument and the evidence paths for certificates, scripts and audit reports. Some supplements are stored with the paper sources.

## Third-order quantum result, 21 December 2026

Read [the overview, §§4.8–4.9](../1-papers/I8-project-overview.pdf) and [the β³ article, Appendix F](../1-papers/I8-beta3-paper.pdf) alongside [the β³ evidence guide](two-loop/beta3/README.md).

- Start with `T2-B3-strict-comparison` for the line and the two boundary counts. Then read `T2-B3-marked-defect` and `T2-B3-seven-current`.
- Follow `T2-B3-survival` for the classical generator. The proof of detection uses this result independently of the graph ratio. For the cancellation criterion follow `T2-B3-graph` and `T2-B3-detection` to `T2-B3-criterion`, `T2-B3-physical` and `T2-B3-existence`.
- The verification records `T2-B3-independent-charge` and `T2-B3-certificate-checks` distinguish complete charge-table agreement, decoding the supplied arrays, and partial regeneration from wave data. For the notes, comparison log, coordinates and small verification programs extract [appendix-F.zip](../1-papers/src/beta3/appendix-F.zip) into a fresh directory and read its README.

- For the ordinary realization read [Q](../1-papers/I8-quantum-twisting-paper.pdf), §§7–11 and Appendix A, with E, Proposition 6.26 and Appendix G. Start with `T2-QC-ward`, then `T2-QC-transport` and `T2-QC-heat`. The two routes have different assumptions. The ordinary route is indexed by `T2-B3-ordinary`. The positive-line argument in E supplies detection.
- The [comparison inventory](two-loop/quantum-comparison/archive-inventory.tsv) identifies the comparison records by their original hashes. Since 22 December 2026 all thirteen are public in `two-loop/quantum-comparison/record/`, as produced, except that the published copy of QC-ER omits two third-party files. For fourth order see `T2-QC-variation` and the open questions.

## Map
| Path | Contents |
|---|---|
| `CLAIMS.yaml` | **Start here.** Valid YAML with top-level keys `claims:` and `open:`. Each claim has an id, statement, status, paper section, evidence files, audit reports (`audits:`, possibly empty) and dependencies (`depends_on:`). The `open:` list is the single maintained list of open items. |
| `audits/` | Reports of the independent AI auditor agents. Each auditor did not produce the work it audited and worked from a written brief; the briefs are in `provenance/collab/audit-order3/` and `provenance/collab/order2/`. Each report carries an editorial note at the top: it says where the report's open points were later addressed and notes that its local links were rebased into this release. The report texts are otherwise unchanged. Report formats vary. |
| `order-two-code/` | Replay code and data for the order-two paper. Follow `README.md` there; `SHA256SUMS` lists every file. |
| `order-three-code/` | Replay code and data for the order-three paper. Follow `README.md` there. |
| `two-loop/` | The two-loop investigation: can a two-loop anomaly cancel the order-three obstruction? See `two-loop/README.md`. The files up to 17 November are derived, not audited. |
| `two-loop/phase3/` | Evidence for the two-loop paper (claims `T2-*`): a snapshot of the project workspace at 22 November 2026, 08:45Z, with its relative paths. Read `two-loop/phase3/README.md` first (layout, exclusions, redactions, replays). Its audit reports are also in `audits/AUDIT-paper3-*.md` and `audits/AUDIT-two-loop-strategy.md`; the audit briefs are in `two-loop/phase3/work/audit-*/`. |
| `two-loop/s3-over-Q/` | Evidence for the S3 note (claims `T2-S3-*`): a mirror of the workspace paths behind the proof record PROOF-S3, 30 November 2026. Read `two-loop/s3-over-Q/README.md` first, then §8 of the S3 note (`../1-papers/I8-two-loop-S3-note.pdf`): the tested replay commands with explicit paths, and `work/proof-over-Q/run-p1-p4/replay-step4b.sh` for p₄; the final steps take seconds on one core. `work/proof-over-Q/PROOF-S3.md` §5 is the shorthand recipe behind them. The four modular collections are single runs; their provenance is reported (trust base T2). |
| `two-loop/beta3/` | Evidence for the β³ article. Appendix E indexes the numbered releases and the original replays. Appendix F gives the structural argument and independent checks. The project folder `record/` holds 66 numbered archives and their SHA256SUMS. The dated ZIP includes their checksum list and the writing-stage scripts and logs in `checks/`. |
| `two-loop/quantum-comparison/` | [Claim map and scope](two-loop/quantum-comparison/README.md) for the comparison with the ordinary prescription, the inventory of the 13 comparison archives and the archives themselves (`record/`). |
| `supplementary/` | Supplementary proofs by single agents; the status of each is in CLAIMS.yaml (torsion-class and order2-explicit are independently audited, the others are status proved). `supplementary/first-order/`: a short independent proof of first-order uniqueness at ℓ⁶ and an exact five-point computation on the Hyakutake–Ogushi R⁴ candidates (claim X-first-order-shift). `supplementary/toy-sym/`: the method tested on 10D super-Born–Infeld, where the answer is known (claim X-toy-born-infeld). `supplementary/toy-sym-na/`: the same with a cubic vertex, non-abelian super-Yang–Mills (claim X-toy-sym-na). `supplementary/toy-sym-na-component/`: the 11D component order-three pipeline ported to that theory; degenerate (zero source) (claim X-toy-sym-na-component). `supplementary/torsion-class/`: first-order rigidity in superspace without an action (claim O1-superspace-rigidity). `supplementary/order2-explicit/`: the explicit leading order-two coefficients for unit anomaly: factor 54, u = i/1327104, the two torsion-hook reads, a first-order dimension-one example; replay archives (claim O2-explicit-leading). |
| `exploratory/` | Exploratory research notes, not load-bearing for any theorem (status: derived, not audited). `exploratory/moyal/`: the strict-plane Moyal structure and an off-plane functional reading the obstruction through the second Moyal coefficient (claim X-moyal-detection). |
| `provenance/` | The curated research log of 15–17 November 2026: handoffs, reviews, plans, briefs, working proofs and certificates. It is historical, not a required layer for the current proofs. See `provenance/README.md`. |

## Status vocabulary
- **audited**: proved; every finite step is an exact certificate; rechecked by an independent AI auditor, usually with independently written code. An audit can import named inputs. Its scope is the report's own assumption list, so "audited" does not mean that every imported lemma was audited too. Imported claims appear in `depends_on`.
- **verified**: key computations rebuilt by a second agent, without a separate audit report.
- **proved**: proved by the producing agent; independent audit pending.
- **derived**: analysis or a conditional statement by one agent; not audited.
- **conditional**: proved under stated hypotheses.

Labels used in the two-loop paper and its claims (`T2-*`): **single agent** means produced by one AI agent and not checked by another (status proved or derived); **audited** means audited by one AI auditor agent; a **forecast** is a predicted running time or cost, never a measured cost or a bound. Conditional predictions from M-theory, IIA or string theory are not evidence.

No claim has yet been reviewed by human experts. Disagreements and corrections are welcome.

## How to check a claim (worked example: O3-theorem-I)
1. In `CLAIMS.yaml`, O3-theorem-I points to the order-three paper, Theorem I and §1.1 (the four axioms and standing assumptions). It depends on O2-existence, O2-coefficient, O3-reduced-separation, O3-transfer and O3-upper-domain.
2. Its audit is `audits/AUDIT-order3-theorem.md`. Read the verdict and the final assumption list, then the audits of its dependencies.
3. Replay the decisive finite step: in `order-three-code/`, with Python ≥ 3.11, run `python -B replay.py hash`, then `python -B replay.py core`. This checks the frozen data, not a full regeneration; see that README for the other modes and their requirements. Expected output includes "upper zeros 419 11", "mixed residue 950", "cyclic upper zeros … 430" and "core passed".
4. For the history (how the argument was found and which alternatives were refuted), search `provenance/collab/` for the file names cited in the paper or audit.

## Glossary of working labels
| Label | Meaning |
|---|---|
| β | The deformation parameter, the coefficient of I_8 in dG_7. It scales as ℓ_P^6. Order β^j has derivative degree 2 + 6j. In units with Chern–Simons level one, the β³ article finds β = −1 (Corollary 2.10: k²β³ = −1 at level k). That article counts orders with a separate formal parameter z (correction at z², loop parameter ħ_f = z³h) and keeps β for the value of the coefficient. |
| I_8, X_8 | I_8 = (p_2 − p_1²/4)/48 in Pontryagin forms. X_8 = tr R⁴ − (tr R²)²/4 is proportional to it; the constant is absorbed in β. |
| λ, c, t (t_cl) | The R^4 (four-point, order β) coefficient, the D^6R^4 (order β²) coefficient, and the classical normalization. Not the Mandelstam variable t. The forced relation is 10ct = 3λ². |
| extremal, balanced, positive | Components of amplitudes at totally isotropic momenta with maximal allowed boost weight, after removing six charges. See the order-three paper §2. |
| P, D T_3, Λ | The sewn lower source (262 measurements), the classical attachment of the unknown nine-leg tensor, and the separating integer functional. |
| 950, 945 (mod 1009) | Residues identifying two different separating witnesses. They are fingerprints of exact integers, not physical values. |
| 430, 419 + 11, 230, 3813 | Dimension of the cyclic nine-leg upper space; its basis of relative contacts plus upper lifts; rank of its binary image; dimension of the marked space before the root identity (non-variational case). |
| D1–D9, H1–H7, H6 | Diagnostics and hypotheses of the order-three line. See `provenance/collab/certificates/order3-diagnostics/` and `provenance/collab/ORDER3-CONDITIONAL.md`. H6 is the upper-domain statement, now claim O3-upper-domain. |
| N (rigidity) | Reduced tensor-factor count in the stationary complex; not the number of external legs. |
| χ₉ | The class of the order-three obstruction truncated at total BV valence ten (two-loop question). |

## Caveats
- The working documents in `provenance/collab/` link to each other by relative paths, which work inside that folder. Some cite files in earlier raw agent-run archives that are not part of this release. The papers and the code folders do not depend on them.
- Some archived zip files contain local file paths from the machine on which they were produced. They are left unchanged so that the published SHA-256 checksums remain valid.
- The detailed papers' sources and PDFs are the current versions. Copies of earlier builds inside `provenance/` are historical.
