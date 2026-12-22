# Short re-audit of note-4-15 v3

**Checked -- verdict: pass.** All three director-approved abstract passages appear verbatim, allowing for TeX typesetting. FINDING-v2-002 is resolved. The three edits listed in CHANGES-v3.md reproduce the complete v3 source from the sealed v2 source. No other content changed.

**Checked -- seals.** I verified the TeX, PDF and change log against the v3 commitment and reverified all three v2 reference hashes. The v3 TeX SHA-256 is 0206567ba34b94a6ab3af28fed5062a7bf7cc118bf1c31a844a8f371f3130780. The PDF is 495d479b52ea886759f0080f0fb2e04c9785ba57b99ef76c26fb8c079be66665. CHANGES-v3.md is 84900629c5c01e2228aa9bb3a855147ea65c7a59596de45cf8bcc40b48eecfcc.

**Checked -- abstract and complete diff.** The approved end of paragraph 1 and the scope paragraph carry over verbatim from the two CHANGES-v2.md rows. Paragraph 2 now names “the body density of the literal expression (4.15)” and “lift of this density”, exactly as authorized in invariant-check FOLLOWUP-007. Its remaining text is identical. The only other edits are the draft version in the title block and the Section 2 replacement. Applying those three substitutions, each at a unique source location, reproduces the entire decoded TeX exactly, including its line endings.

**Proved -- electric closure.** Section 2 assigns regular locality to the composite \(A=j^*g\) and closure to the electric Bianchi identity. Since \(F_b=d_HC_b\), the contribution of varying the leading fields is \(d_H\delta C_b\), whose horizontal derivative is identically zero. The uniform theorem expressly requires the regular local composite to satisfy \(d_HA\simeq0\) on the classical stationary jets. This resolves the distinction raised in FINDING-v2-002 without imposing a first-order magnetic equation in the classical ideal.

**Checked -- PDF.** Both PDFs have five A4 pages. I compared their extracted text across all pages and inspected the v3 page layout in memory. The differences are the documented text and consequent line wrapping and discretionary hyphenation. The equations, references and remaining text are unchanged. No recompilation or certificate computation was needed.
