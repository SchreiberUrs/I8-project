# Checks made for the β³ article

This directory preserves the original writing-stage checks. The companion comparison of 21 December 2026 is indexed [separately](../../quantum-comparison/README.md). For the 19 December structural comparison and the independent checks in revision 13, see [the parent guide](../README.md), Appendix F and [its supplement](../../../../1-papers/src/beta3/appendix-F.zip). The supplement has its own instructions and expected outputs.

These scripts were written while the article was drafted. They are not part of any numbered I8 release. They read the extracted releases under one parent directory, hard-coded as `/home/claude/P`; change that path to run them elsewhere. Every script is read-only on the releases. Run with Python 3.12 (NumPy for `indep_check.py` and `sym4_lambda4.py`), as `python3 -B <script>.py > <script>.log`, and compare with the log here.

| Script | Supports | Result | Time |
|---|---|---|---|
| `detector/hash353.py` | Remark 5.7, input digest | rebuilds the 353 input records independently; SHA-256 8761e0c1…4229, equal to R236 structure/ARTICLE | <1 s |
| `detector/decode.py` | Lemma 5.8(a), transcription | factor lists of 121 raw, 229 dyad and 3 cubic records agree; all 285 dyad records satisfy length = 16 − h | <1 s |
| `detector/indep_check.py` | Lemma 5.12, Lemma 5.13 | own decoder of R222 integers222.gz, panel222.gz, kernel222.gz; rank of E_J mod 1009 is 1383 with determinant residue 337; residues (909, 0), (309, 1) | 23 s |
| `detector/g3check.py` | recount of the affine bound | re-enumeration of R207 DIRECT §3 at (h, j) = (9, 14) | <1 s |
| `detector/ratio.py` | Theorem 2.8 | λr(K_c)/λr(O) = −9/512 exactly | <1 s |
| `detector/readings.py` | Lemma 5.15ff | r(K_c)_0, r(O)_0, the 262 nonzero entries of r(K_c) + (9/512) r(O) | <1 s |
| `injectivity/arith.py` | §3 arithmetic | exact rational checks of the reading and units | <1 s |
| `injectivity/sym4_lambda4.py` | the four-lift comparison and the Euler table | dim (Sym⁴Λ⁴ℂ¹¹)^SO(11) by a Weyl alternating sum | seconds |
| `injectivity/ham_rel.py` | the current comparison, relative Hamiltonian count | run with arguments `2 4 6 8 10`; homology upper bounds from modular ranks; zero at grades 2, 4, 6, 10, one class at grade 8 | 7 s |
| `transport/ledger.py` | §6 sign ledger | loop prefactor G¹²/W¹³ = −2⁻¹⁷ and the ledger products | <1 s |
| `transport/units2.py` | Lemma 6.13, units | frame invariant and the class ratio in several frames | <1 s |

All logs here were produced in the cloud workspace on 18 December 2026; `arith` and `sym4_lambda4` were rerun and match their earlier logs. On 22 December 2026, for revision 15 of the article, all eleven scripts, `ham_rel.py` included, were rerun against the public record and match these logs; `indep_check.py` differs only in its two timing lines. The outputs are in [`../reruns/`](../reruns/README.md).
