# The I8 project: curvature corrections to eleven-dimensional supergravity
*Steps in computational M-theory*

This folder is the public record of a research project on the leading higher-curvature correction of eleven-dimensional supergravity: the C∧I_8 term together with its R^4 partner, as expected in M-theory. The question is how far this correction can be consistently completed, order by order, in the superspace formulation of Giotopoulos–Sati–Schreiber. In that formulation, supergravity is characterized by Bianchi identities for super-flux densities, dG_4 = 0 and dG_7 = ½G_4G_4 + βI_8.

## Results (status of 21 December 2026)

- **Through second order the corrected theory exists.** There are constitutive laws (seventeen natural families, of which two, the bosonic G₇ slot, i.e. the corrected duality G₇ = ⋆G₄ + O(β), and the mixed spinor torsion ρ₁,₁, are implied by the others and the Bianchi identities; specified by finite constructive recipes) for which the corrected superspace Bianchi identities are equivalent to the equations of motion of a corrected supersymmetric action, and both descriptions are flat deformations. The action is unique up to field redefinitions in the variational sector. Consistency alone forces a D^6R^4 term with coefficient 3/10 relative to the square of the R^4 coefficient. This is the value predicted via string theory and its conjectured dualities.
- **At third order no local classical extension exists.** There is no consistent formal, local, classical extension about flat spacetime through order β³ (Planck-length power ℓ^18). This holds with or without an action, in the single-Planck-length expansion, and for deformed superspace Bianchi systems. Under stated hypotheses, two-loop quantum effects lift it exactly at β = −1; see the next item.
- **At third order the two-loop anomaly cancels the obstruction exactly at β = −1, under stated hypotheses.** In units with Chern–Simons level one, the corrected theory admits a local perturbative solution of the renormalized quantum master equation of the specified two-loop prescription about flat space through third order if and only if β = −1. Either of two local anomaly-inflow hypotheses gives this value independently. The twisted test detects the whole one-dimensional ordinary obstruction group. This resolves the question posed by the two-loop paper and goes beyond the necessary condition on a finite set of tests in the S3 note. The model, analytic prescription and physical normalization retain their stated hypotheses. A physical quantum field theory and higher orders are outside the claim.

**21 December · Two companion papers.** [The two-loop BV anomaly](1-papers/I8-quantum-twisting-paper.pdf) derives a local Ward identity for a specified ordinary prescription and compares its two-loop term with the semi-topological twist. There the projected coefficient is −1/(2²⁷ 3⁵ π¹⁰) times a graph tensor. [Revision 14 of the third-order article](1-papers/I8-beta3-paper.pdf) combines this comparison with the graph identity and the detection argument. The hypotheses governing the physical coupling and loop measure remain explicit. The first variation enters the next order, whose existence question is still open.

**What changed on 19 December.** In the semi-topological twist one can now identify the positive obstruction line before evaluating a graph. Every positive class at the relevant weight and degree has a representative obtained by applying all ten charges. Two such representatives are equivalent precisely when their difference has a primitive of the same restricted kind. The detector must still annihilate two additional boundary directions in the full positive complex. A separate calculation shows that the classical current O generates the line and that the two-loop graph represents −9/512 times its class. See [the overview, §4.8](1-papers/I8-project-overview.pdf), [the β³ article, Appendix F](1-papers/I8-beta3-paper.pdf) and [the verification record](2-evidence/two-loop/beta3/README.md).

**Status.** AI agents (OpenAI Codex/GPT and Anthropic Claude models) produced the results under human direction. **Human expert review remains outstanding.** Independent AI auditors or separate implementations checked many of the claims. For β³ a second implementation reproduced the specified charge tables in full. Independent reconstruction of the marked panel and detector remains partial. [The claim index](2-evidence/CLAIMS.yaml) records the hypotheses, dependencies, evidence and audits for each claim. See `T2-B3-*` for the third-order quantum result.

## How to navigate

| Folder | For whom | Contents |
|---|---|---|
| [1-papers/](1-papers/) | human readers | the project overview and the seven detailed write-ups (PDF, with LaTeX sources) |
| [2-evidence/](2-evidence/) | careful readers and their AI agents | the claim index CLAIMS.yaml, the independent audit reports, replay code and data, the two-loop investigation (with the evidence for the two-loop paper in two-loop/phase3/, for the S3 note in two-loop/s3-over-Q/ and for the β³ article in two-loop/beta3/), supplementary proofs, exploratory notes, and the curated research log |
| 1-papers_26-11-22.zip, 2-evidence_26-11-22.zip | offline use | archives of the two folders as of 22 November 2026; the evidence archive also contains this README and LICENSE.md |
| S3-release_26-11-30.zip | offline use | archive of what the release of 30 November 2026 added: the S3 note with its sources (1-papers/) and its evidence (2-evidence/two-loop/s3-over-Q/), with this README and LICENSE.md |
| second-superinvariant-release_26-12-03.zip | offline use | the 3 December 2026 second-superinvariant note, sources and evidence, the corrected T1 audit, updated claim index and paper listings, this README and LICENSE.md |
| beta3-release_26-12-18.zip | offline use | the 18 December 2026 β³ article with its sources, its evidence (2-evidence/two-loop/beta3/, without the 66 cited research releases, which are in 2-evidence/two-loop/beta3/record/ with their checksums), the updated claim index, paper listings and evidence READMEs, this README and LICENSE.md |
| overview-release_26-12-18.zip | offline use | the project overview as rewritten on 18 December 2026 with its sources, the updated paper listing, claim index and β³ evidence README, this README and LICENSE.md |
| beta3-structural-release_26-12-19.zip | offline use | the 19 December overview and β³ article (revision 13), both PDFs and source trees, the Appendix F supplement, the claim index, guides, β³ checks, research archive checksums and licence. The 66 numbered archives remain separate in `2-evidence/two-loop/beta3/record/`. |
| quantum-comparison-release_26-12-21.zip | offline use | 21 December companion papers and overview with sources, claim index, updated guides, comparison inventory, existing Appendix F supplement, writing-stage checks, numbered archive checksums and licence. The 13 private comparison archives are excluded. |

Start with **1-papers/I8-project-overview.pdf**. Its §2.2 states the problem and the outcome (Theorem 2.7), and its §3, "Nature of the proof", explains how the results came about, how they relate to the literature, and how far they can be trusted. For the current state of the third-order question, read the abstract and §1 of **1-papers/I8-beta3-paper.pdf**. For the quantum comparison see **1-papers/I8-quantum-twisting-paper.pdf**, especially §§7–11, and its [evidence guide](2-evidence/two-loop/quantum-comparison/README.md). If you want an AI agent to examine the evidence, point it to **2-evidence/README-for-agents.md**. SHA256SUMS.txt lists checksums for the archives.

## Contributing

The project is meant to develop openly, in the manner of an nLab wiki page. Anyone may contribute checks, corrections, extensions or simplifications, provided the contribution is announced and opened to scrutiny. Each claim in 2-evidence/CLAIMS.yaml has an id; please refer to it, and include the exact commands and outputs of any computation. The open problems are listed under `open:` in CLAIMS.yaml and at the end of the overview. To contribute or report problems, use the project page below.

## Licence

Everything in this folder is dedicated to the public domain under CC0 1.0; see [LICENSE.md](LICENSE.md). Cited third-party works are referenced, not reproduced.

## Location

Project page: https://ncatlab.org/schreiber/show/The+I8+Project
