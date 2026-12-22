# Evidence for the quantum comparison

The [inventory](archive-inventory.tsv) gives the full SHA-256 digests of the research archives referred to by [E, Appendix G](../../../1-papers/I8-beta3-paper.pdf) and [Q, Appendix B](../../../1-papers/I8-quantum-twisting-paper.pdf). Twelve are named in E. Q also uses the positive-heat archive. Some of these archives occur inside others, so the thirteen identifiers do not count independent checks.

These digests identify the original working records. Since 22 December 2026 the thirteen archives themselves are public in [`record/`](record/), as produced, with their checksums in `record/SHA256SUMS`. One exception: the published copy of QC-ER (`I8-beta3-QC-E-Q-resume-Michishita-v2-20261221T100653Z-public.zip`, SHA-256 abc53d07c2b374415d2ad0f5902f7bf6168084b9868ded422b7ea800dc0afd6f) omits a copy of the third-party paper Y. Michishita, *A Master Action for D=11 Supergravity in the Component Formulation*, arXiv:1606.08171, and its TeX source, which the original (74f310e0…, listed in the inventory) contains. It is otherwise identical and records the omission in `REDACTION.md`. Each archive unpacks into its own folder; unpack each into a new empty directory.

The records contain local paths of the machines they were made on, and their handoff notes contain process instructions. They are working records, not reviewed publications. The replays of QC (`verify.py --replay`, 35 programs), QC-PW `P04/dictionary/check.py`, QC-PW `P01/real/check.py` and QC-JR `check.py` were repeated on 22 December 2026 and match their logs; see [`../beta3/reruns/`](../beta3/reruns/README.md).

[`checks/`](checks/) holds the companion's check script cited after Q, Corollary 11.7 (`load-minor-check.py`), with the log of its run on 22 December 2026 and a run record.

The files used to typeset the papers are included. Rebuilding the papers checks their presentation and cross-references. It does not replay the mathematical evidence.

## Reading the claims

| Question | Statements | Scope |
|---|---|---|
| Which anomaly is being compared? | Q, Definition 4.1 and Theorem 7.1 | A fixed-source prescription, in the specified gauge and renormalization scheme. The one-loop local Ward coefficient vanishes on the family. |
| What is preserved by twisting? | Q, Theorem 8.2, Corollary 9.3 and Remark 9.4 | At the master the representatives agree up to an explicit BV boundary under the prescribed path hypotheses. The analytic comparison and its evaluation use different domains. |
| Which number is calculated? | Q, Theorem 11.5 | The projected coefficient in the restricted heat model is −1/(2²⁷ 3⁵ π¹⁰) times Θ₀. It already contains the loop weight in Q's conventions. |
| Which existence result uses it? | E, Theorems 2.8–2.9 and Proposition 6.26 | The graph identity, detection and physical normalization enter in E. The ordinary and reduced routes have separate hypotheses. |
| Where does the variation enter? | Q, Theorem 12.1 and Proposition 12.4 | The variation is coupled to the lower history. Its projected evaluation needs a matched direction. Fourth-order existence remains open. |

The full physical normalization, global quantum theory and all higher-order existence claims lie outside this comparison. E, Appendix F retains its earlier proof supplement in [appendix-F.zip](../../../1-papers/src/beta3/appendix-F.zip).
