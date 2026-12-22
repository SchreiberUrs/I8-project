# Evidence for the β³ article (claims `T2-B3-*`)

Article: `../../../1-papers/I8-beta3-paper.pdf`, *Curvature-corrected eleven-dimensional supergravity exists through third order as a local solution of the renormalized quantum master equation*, frozen 18 December 2026. Sources: `../../../1-papers/src/beta3/`.

## Result

Under the hypotheses M, G, P1–P4 and N1–N3 stated in the article, eleven-dimensional supergravity with its eight-derivative C∧I₈ correction admits a local perturbative solution of the renormalized quantum master equation of a specified two-loop prescription, about flat space, through third order in the correction, if and only if β = −1. Here β is the coefficient in dG₇ = ½ G₄∧G₄ + β I₈ in units with Chern–Simons level one. Either of two local anomaly-inflow hypotheses (N4) gives β = −1 independently.

The article does not construct a physical quantum field theory, a physical measure or unitarity, and says nothing beyond third order (§1.4).

## Where the evidence is

**Appendix E of the article** is the evidence index. For each claim it gives the sources in the research record, the type of certificate and its rerun status, and it gives the reproduction commands.

**The research record.** Source pointers of the form `R<N> dir/FILE` refer to the numbered research releases `I8-round<N>.zip`. They are in `record/`.
- The evidence is frozen at R233; the article also cites R236 (input digest) and R237 (common evaluation).
- `record/` holds the 66 cited archives, 124,113,046 bytes in all, published as produced. Releases R9–R19 are nested in R20. `record/SHA256SUMS` lists their checksums.
- The archive pins given in Appendix E are SHA-256 9745868509b3ac0691ede3e7811466ba71fe582da4c0c6bec650b311baa93326 for `I8-round230.zip`, whose ledger covers releases through R229, and a7c9ad57cfa9df4dd939eb56728d7ddc626635e4375e8e132f6975882ada6bc6 for `I8-round237.zip`, whose ledger covers R230–R236. The archives in `record/` match both pins, and each of the other 65 matches its entry in the ledger `ARCHIVES.sha256` of R230 or R237.
- Each archive unpacks into a folder of its own name: `unzip -q record/I8-round<N>.zip -d <parent>` gives `<parent>/I8-round<N>/`. The reproduction commands of Appendix E and the scripts in `checks/` assume this layout.
- **Published as produced.** No file in an archive was edited, so that every checksum still holds. The records contain local paths of the machines they were made on. Their handoff notes (`HANDOFF.md`, `START-HERE.md` and similar) also contain the project's standing instructions to keep this work independent of a separate investigation (the π₀ project). They include remarks on that investigation's status. They are process notes, not evidence. No data or file of that investigation is in these releases, and the article does not use any.
- Releases of the record that the article does not cite are not included.

**`checks/`** contains the checks made while writing the article, which are not part of any release. Each has a script and a log, and `checks/README.md` lists them. They cover:
- the input digest;
- the decoding check of the evaluated cochains;
- an independent decoder of the R222 data;
- the G3 recount;
- the ratio −9/512;
- the arithmetic, ledger and unit checks.

The scripts read the releases, unpacked as above, from a parent directory hard-coded as `/home/claude/P`; change that path to run them elsewhere.

## Review

The text was revised over several rounds against reviews by the project's expert AI agent, which signed off v10 (the mathematical text) and v11 (the new abstract and the conversion to β). The published v12 differs from v11 only in its title. An independent AI reader checked an earlier draft (v5), including exact recomputations of the numerical identities listed in its report, and found no numerical error; its findings were addressed. The expert agent states that it did not independently reproduce every archived computation, and that its review covers the correspondence of the text with the research record, not an independent audit of the underlying mathematical or analytic inputs. Nothing has been reviewed by human experts.

## Rerun status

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
