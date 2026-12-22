# Evidence for the β³ article (claims `T2-B3-*`)

Article: `../../../1-papers/I8-beta3-paper.pdf`, *Curvature-corrected eleven-dimensional supergravity exists through third order as a local solution of the renormalized quantum master equation*, revision 14, 21 December 2026. Sources: `../../../1-papers/src/beta3/`.

## Result

Under the hypotheses M, G, P1–P4 and N1–N3 stated in the article, eleven-dimensional supergravity with its eight-derivative C∧I₈ correction admits a local perturbative solution of the renormalized quantum master equation of a specified two-loop prescription, about flat space, through third order in the correction, if and only if β = −1. Here β is the coefficient in dG₇ = ½ G₄∧G₄ + β I₈ in units with Chern–Simons level one. Either of two local anomaly-inflow hypotheses (N4) gives β = −1 independently.

The article does not construct a physical quantum field theory, a physical measure or unitarity, and says nothing beyond third order (§1.4).

## Ordinary realization and companion

The same signed criterion holds for the specified Lorentzian prescription on the full minimal frame with a compatible lower pair under M, G and OR1–OR3 (Proposition 6.26). OR4 supplies the real solution under its reality conditions. OR5 enters the real reading of the coupling. The physical interpretation uses the stated N hypotheses.

[The companion article](../../../1-papers/I8-quantum-twisting-paper.pdf) provides the quantum comparison under the assumptions listed in E, Appendix G and Q, Appendix A. For matched reduced data it supplies P2 and the common heat evaluation P4. Lemma 6.7 of E gives P3 for the retained product. A comparison starting on the full frame requires the additional matching stated in Q §10. See [the comparison inventory and guide](../quantum-comparison/README.md).

## The structural argument

[Appendix F](../../../1-papers/I8-beta3-paper.pdf) separates the calculation of the positive group from the identification of its generator. The following entries are in [CLAIMS.yaml](../../CLAIMS.yaml).

| Claim | What the proof uses |
|---|---|
| `T2-B3-strict-comparison`, Theorem F.1 | At weight 25 for unextended E(5∣10), the grade-15 distribution row, its strict image and the positive joint complex give isomorphic lines in degree ten and vanish in degree nine. The dimension is 1055 − 355 − 699 = 1. The proof uses geometry and finite ranks independently of the graph, marked evaluations and detector. |
| `T2-B3-marked-defect`, Proposition F.2 | The defect fills the 1383-dimensional adjoint target and has an eleven-dimensional kernel. The geometric upper bound is matched by an evaluated minor with residue 337 modulo 1009. |
| `T2-B3-seven-current`, Proposition F.3 | At input grade five the differential between the two weight-15 joint spaces is an isomorphism of lines. This fixes the seven-current. The classical cocycle O has trace −P. The native graph cocycle is established separately. |
| `T2-B3-survival`, Proposition 3.2 | The integer detector kills every positive boundary and is nonzero on O. This identifies the generator without using the graph ratio. The injection of Theorem F.1 gives survival in unrestricted integrated cohomology. |
| `T2-B3-graph`, Theorem 2.8 | The graph calculation gives [Θ₀] = −(9/512)[O] in the positive group and its image. Theorem 2.7 concerns detection of the ordinary obstruction group. |

Every positive class in degree ten has a strict representative. If a strict cochain is a positive boundary, it has a strict primitive. This explains why one may compute the group in the strict image even though the detector on the full complex must kill 355 boundary directions, two more than the 353 strict ones. The injection makes no assertion about the rest of unrestricted cohomology.

## Independent checks in revision 13

Extract [appendix-F.zip](../../../1-papers/src/beta3/appendix-F.zip) into a fresh directory. Its README guides the reader through notes A–E and E-B1, the three small Python checks and their expected outputs. The supplement includes comparison records and coordinate masks. Full production data and the independent evaluators are outside its scope.

- **Charge tables.** A second implementation agreed at all 132,300 modular positions and all 24 exact cubic entries. The 8,712 fresh raw entries were checked individually after the initial projection test. See `charge-comparison.log` and `T2-B3-independent-charge`. The two codes used common definitions and prescribed data.
- **Supplied certificates.** An independent decoder checked the minor, all 15,213 entries of EΛ = 0, the positive diagonal free block, all 353 strict zeros and all eleven marked contractions. Full regeneration of the marked panel and all 21 detector groups used the original implementations.
- **Independent reconstruction.** Six marked columns matched at 8,298 stored positions. In a separate test, 208 historical comparisons and 384 six-column comparisons overlapped at 156 entries. Structural zeros added 24, giving 460 of 512. The 52 nonzero witnesses were already counted. The 52 uncovered entries were words 1280 and 1407 on 26 rows. The detector samples covered 71 + 283 − 16 = 338 of 36,687 group–word pairs. For group 02 at word 1456 the external test was of the signed weighted sum alone. See `T2-B3-certificate-checks` and §F.3.

No discrepancies were reported on the tested entries. The selections give no statistical error rate. The graph proof uses the full certificates. These finite checks do not verify the analytic estimates used in the companion.

## Where the evidence is

**Appendix E of the article** is the evidence index. For each claim it gives the sources in the research record, the type of certificate and its rerun status, and it gives the reproduction commands.

**The research record.** Source pointers of the form `R<N> dir/FILE` refer to the numbered research releases `I8-round<N>.zip`. They are in `record/`.
- The original record through R233 is supplemented by R236 (input digest) and R237 (common evaluation). Revision 13 adds the separate Appendix F supplement. The dated release ZIP includes `record/SHA256SUMS`. The numbered archives themselves remain in the project folder.
- `record/` holds the 66 cited archives, 124,113,046 bytes in all, published as produced. Releases R9–R19 are nested in R20. `record/SHA256SUMS` lists their checksums.
- The archive pins given in Appendix E are SHA-256 9745868509b3ac0691ede3e7811466ba71fe582da4c0c6bec650b311baa93326 for `I8-round230.zip`, whose ledger covers releases through R229, and a7c9ad57cfa9df4dd939eb56728d7ddc626635e4375e8e132f6975882ada6bc6 for `I8-round237.zip`, whose ledger covers R230–R236. The archives in `record/` match both pins, and each of the other 65 matches its entry in the ledger `ARCHIVES.sha256` of R230 or R237.
- Each archive unpacks into a folder of its own name: `unzip -q record/I8-round<N>.zip -d <parent>` gives `<parent>/I8-round<N>/`. The reproduction commands of Appendix E and the scripts in `checks/` assume this layout.
- **Published as produced.** No file in an archive was edited, so that every checksum still holds. The records contain local paths of the machines they were made on. Their handoff notes (`HANDOFF.md`, `START-HERE.md` and similar) also contain the project's standing instructions to keep this work independent of a separate investigation (the π₀ project). They include remarks on that investigation's status. They are process notes, not evidence. No data or file of that investigation is in these releases, and the article does not use any.
- Releases of the record that the article does not cite are not included.

**`checks/`** contains the checks made while writing the article, which are separate from the numbered releases. Each has a script and a log, and `checks/README.md` lists them. They cover:
- the input digest;
- the decoding check of the evaluated cochains;
- an independent decoder of the R222 data;
- the G3 recount;
- the ratio −9/512;
- the arithmetic, ledger and unit checks.

The scripts read the releases, unpacked as above, from a parent directory hard-coded as `/home/claude/P`; change that path to run them elsewhere.

## Review

The text was revised over several rounds against reviews by the project's expert AI agent, which signed off v10 (the mathematical text) and v11 (the new abstract and the conversion to β). The archived v12 differs from v11 only in its title. Revision 13 adds the structural argument and independent checks described above. Revision 14 adds the ordinary realization and the comparison with the companion. Both articles underwent a joint citation check. An independent AI reader checked an earlier draft (v5), including exact recomputations of the numerical identities listed in its report, and found no numerical error; its findings were addressed. The expert agent states that it did not independently reproduce every archived computation, and that its review covers the correspondence of the text with the research record, not an independent audit of the underlying mathematical or analytic inputs. Nothing has been reviewed by human experts.

## Original replays and regeneration

Appendix E records what was replayed for the article on archived data and what was regenerated from original inputs. Among these:
- the R222 full replay;
- the affine reconstruction, the kernel solves and all 21 direct contractions;
- the R208 panels;
- the R205 ranks;
- the R207, R16, R220 and R221 checks;
- the R218 replays;
- the R237 common evaluation;
- R219 `three219.py`.

All match their archived logs.
