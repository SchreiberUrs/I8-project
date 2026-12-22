# The twisted route · Status addendum 04

**27 November 2026 · Workspace draft for the controller · Prepared under human direction**

**Checked.** At the second prime, the registered all-plus row alone passed all 32 conditions. Its coefficient agrees with the advance prediction \(+9/512\). Two primes now identify that scalar uniquely within the registered reconstruction bound. Proving the projected equation over \(\mathbb Q\) still requires reconstruction of the underlying 262 rows. [Second-prime preregistration](PREREGISTRATION-S3-ADDENDUM-05.md) · [Controller’s readout check](../../s3-run-p2/CONTROLLER-READOUT-CHECK.md)

## Modular evidence

| Status | Result |
|---|---|
| **Checked · preregistered verdict (a)** | At \(p_2=67{,}108{,}837\), orientation 2, \(\epsilon=-1\), the five positive shape signs give \(c=22{,}413{,}303\). One coordinate fixes \(c\) and the other 31 pass. This was the only passing hypothesis among 16. G1’s independent consumer reproduced both prime residues from the raw collections. [Readout](../../s3-run-p2/READOUT-67108837.json) · [G1’s confirmation](../../crt-consumer-G1/outbox/REPORT-crt-consumer-p2.md) |
| **Checked · scalar reconstruction** | With \(c_1=40{,}501{,}245\bmod 67{,}108{,}859\), the two residues give \(x=2{,}401{,}332{,}250{,}017{,}864\) modulo \(M=4{,}503{,}597{,}479{,}886{,}983\). The exact identity \(512x-9=273M\) and \(2(47{,}453{,}121)^2<M\) give the unique reduced fraction \(9/512\) for \(\lvert n\rvert,d'\le47{,}453{,}121\). [Controller’s CRT check](../../s3-run-p2/CONTROLLER-READOUT-CHECK.md) |
| **Proved · four-prime recovery bound** | Each raw orientation-2 row \(X\) has \(dX\in\mathbb Z\), with \(d=2417884094545920000\) and \(\lvert dX\rvert\le B=4783217051294004635153056990494\). The four-prime product exceeds \(2B\) by \(10715925935142319727558559925841\). Four complete authenticated collections suffice to recover every row exactly and then test the rational projection. This supersedes the five-prime schedule in Status Addendum 03. [Bound](../../char0/outbox/REPORT-four-primes.md) · [Independent verification](../../audit-parent/outbox/VERIFY-four-primes.md) |
| **Reported · run status at 04:30 UTC** | The third prime, \(67{,}108{,}819\), started at 00:34 UTC on 27 November. The fourth, \(67{,}108{,}777\), awaits Urs’s authorization. The rational loop result remains open. [Controller’s update](../../s3-run-p2/CONTROLLER-READOUT-CHECK.md) · [Commission](../../strategy/agent-A/inbox/FOLLOWUP-067.md) |

## Physical normalization

**Checked twice, with the target known.** Two teams independently implemented the four physical reads. In the files’ convention they obtain \(\kappa_W=-1/4\), \(E=-1/2\) and \(\mathrm{geo}=2\), \(J=+1\), and \(K_{\rm read}=-8\beta\kappa_{\rm seed}\). Both matched the polarized quintic seed to the classical column with \(f=1\). The magnitude \(9/512\) was derived after the first-prime readout and registered before the second. [Physical-reads comparison](../../audit-units/COMPARISON-physical-reads.md) · [First-prime chronology and corrected signs](TWISTED-STATUS-ADDENDUM-03.md)

**Re-derived · finite parts of \(R_{\rm rem}=0\).** Both teams checked the source cancellation, the mixed spin rows, the attachment projection and the §4 weight count. Physical-reads-F also re-derived the §5 rank and the Chevalley–Eilenberg exclusion. **Reported only** are the stage 8 §4 homological inputs (shifted valence four, module and regularity facts, and the equivariant primitive) and the exhaustiveness of the §5 primitive list. The physical reads also import the Chern–Simons coefficient \(1/6\) and the cubic cyclic transfer. [Physical-reads comparison, final update](../../audit-units/COMPARISON-physical-reads.md)

**Proved · supersymmetry-ghost background closed.** On the transported complex, rescaling \(r\) changes the classical and loop multipliers by the same power. Their ratio has weight zero, including at \(r^2=-2\). The extra per-loop density factor in AUDIT-units §7 is exactly 1. The physical Chern–Simons phase remains a separate factor. This closes the background-sign and density questions left open in Addendum 03. [Two independent determinations and controller replays](../../orientation/COMPARISON-ghost-background.md)

## Reading the released files

- **Documentation · top-coefficient convention.** In this status record and π0’s files, read an 11-form by its **raised (multivector) top coefficient**. In coordinate differential-form orientation \(J=-1\) and \(K_{\rm read}=+8\beta\kappa_{\rm seed}\). Both change sign together, preserving \(K_{\rm read}^3/J\) and \(c\). Mixing the readings reverses \(c\). This qualification applies to the units table and stage 9. [Units table](../pi0/outbox/CONVENTIONS-units.md) · [Stage 9](../pi0/outbox/REPORT-pi0-stage9.md) · [Audit finding](../../audit-units/COMPARISON-physical-reads.md)
- **Documentation · superseded stage 6 signs.** Stage 6 prints \(K_5=+\beta\kappa_{\rm seed}/4\) and \(b_{\rm tw}=-32\beta\kappa_{\rm seed}\). For this seed use the completed stage 8 values \(K_5=-\beta\kappa_{\rm seed}/4\) and \(b_{\rm tw}=+32\beta\kappa_{\rm seed}\). [Stage 6](../pi0/outbox/REPORT-pi0-stage6.md) · [Stage 8](../pi0/outbox/REPORT-pi0-stage8.md)

**Conditional · physical cancellation.** The target uses the external Chester–Pufu–Yin input \(\alpha=\ell_{11}^6/384\). Physical cancellation also requires the twist and class identifications π0–π3, the physical measure, and the marked lower comparison in Hypothesis 7. The projected equation is \(NA_R-k=cNP\), with the link term \(k=Nr(K_{2,\mathrm{link}})\) open. The independent rechecks strengthen the post-hoc magnitude determination. [Premises π0–π3](TWISTED-STATUS.md) · [Marked lower class](../../strategy/agent-A/pi3/STATEMENT-twisted-class-equation.md) · [Link assessment](../../link-term/outbox/REPORT-link-term.md)

<details>
<summary>Source commitments · verified SHA-256</summary>

| Source | SHA-256 |
|---|---|
| [Second-prime preregistration](../../twisted/shared/PREREGISTRATION-S3-ADDENDUM-05.md) | `daf34f4fe155f35a73e080fed2eda08520d6215c92d3d708c675ce613de09012` |
| [Second-prime readout](../../s3-run-p2/READOUT-67108837.json) | `ee73d3aa5de603381f64350e2af3b347db310f0eec03c6df4790c6f66ca9ac80` |
| [Second-prime collection](../../s3-run-p2/results/s3_result.json) | `51f11d90b7380ed9e1a757524f4df9b828124789dfe93e37bed9d5682afc8db9` |
| [Independent second-prime consumer](../../crt-consumer-G1/outbox/REPORT-crt-consumer-p2.md) | `8ffc2fd29e3c1e9a38d90b4f52e68f28c5a7a98aabf0c86ade3bd383af7cc8ba` |
| [Four-prime denominator and height](../../char0/outbox/REPORT-four-primes.md) | `4dbca22381338a155506231f20633a52b6dda4245b613878f68d142105087785` |
| [Independent four-prime verification](../../audit-parent/outbox/VERIFY-four-primes.md) | `600a5b49c7a087393e2db5eebdee25660529ca8b1597fcd63b90438306a0ee60` |
| [Ghost background · orientation](../../orientation/outbox/REPORT-ghost-background.md) | `ac3a470f83ead4b22c83c36969c0e5b6dd5727c7d78a8da09714e2e32eb6ec6c` |
| [Ghost background · link term](../../link-term/outbox/REPORT-ghost-background-L.md) | `bbb4fa7c45214a2c55db041492b5bab23fe11c484208742c8b02a00322c0470a` |
| [physical-reads-G2](../../physical-reads-G2/outbox/REPORT-physical-reads-G2.md) | `fcfbf6852ffc34c517719053e48c56e88d412547f2e561e019f43d62f95c8300` |
| [seed-normalization-G2](../../physical-reads-G2/outbox/REPORT-seed-normalization-G2.md) | `b92593c4821b4962e0c5160cb7042158eb309cdd1ddee13e9c16a2f1cc606255` |
| [Rrem-partial-G2](../../physical-reads-G2/outbox/REPORT-Rrem-partial-G2.md) | `de8aa5844a87d623dd3dc24bd3436916bf0563aab710284bce71e2476a5662b4` |
| [Rrem-complete-G2](../../physical-reads-G2/outbox/REPORT-Rrem-complete-G2.md) | `dd25941d9d2ca639579cb2609edd3bc1e123f2144456c7e2a226ca75d5492470` |
| [Rrem-mixed-spin-G2](../../physical-reads-G2/outbox/REPORT-Rrem-mixed-spin-G2.md) | `11596898dec51460b222f7a892435a262a4f8eda9f2ccc8d10274b756003cc84` |
| [physical-reads-F](../../physical-reads-F/outbox/REPORT-physical-reads-F.md) | `38f6fcec2a5d1a5e4dfe87b7505abb6d3aa2b416e75b57d8fdcf8f9328af4b59` |
| [seed-normalization-F](../../physical-reads-F/outbox/REPORT-seed-normalization-F.md) | `b43f6592bfe46482ee0bc8e1d6bf3729238116c09c07b5fd23ec7787ee1ca651` |
| [Rrem-F](../../physical-reads-F/outbox/REPORT-Rrem-F.md) | `a9e6dc201bdb8dc93cf9c9217598c5579c29f6fa2fea2507bbd062f116f87593` |
| [Rrem-complete-F](../../physical-reads-F/outbox/REPORT-Rrem-complete-F.md) | `1c2f7a64ab42bdc7e030b76ae897e80918b5f044bca99d9f5d1d73dca5711832` |
| [Rrem-mixed-spin-F](../../physical-reads-F/outbox/REPORT-Rrem-mixed-spin-F.md) | `c7a3f8775266a3b9c46980dd7765bcd0d01d13b88f4939615069d1ec78d30ac1` |
| [Rrem-complete-F-addendum](../../physical-reads-F/outbox/REPORT-Rrem-complete-F-addendum.md) | `732e304ec1782e16cf107b7d2892f5b5be165f16ba6d7c0594a92eceaef57613` |

</details>

COMMIT (SHA-256 of all preceding UTF-8 bytes) `f4cc5759d00b9fd1676f946d0ed5873e245dc90d8f2f7e89c5c0801b749366cf`
