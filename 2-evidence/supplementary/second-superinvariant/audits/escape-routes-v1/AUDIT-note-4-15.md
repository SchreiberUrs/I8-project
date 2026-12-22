# Audit of the sealed note on Souères–Tsimpis Eq. (4.15)

**Verdict — checked, pass with one minor abstract clarification.** The note establishes that the body density is a local horizontal divergence on classical stationary jets, and that any proper ordinary BV lift has zero class in the specified eleven-dimensional CJS category. The quotations, equation numbers, product-rule signs and interpretation of the authors’ first-order claim are accurate. State the body result and the BV-lift consequence separately in the abstract. The proof and its physical conclusion stand. See FINDING-003.

**Checked specimen.** The controller requested a read-only audit of invariant-check/note. I verified all three SHA-256 entries in the peer seal. The audited artifacts are identified below, relative to invariant-check/.

```text
c7a88693da4f834f4f16e19295487e12ccd0feac2da1ae83c1053c8254ce948e  note/note-4-15.tex
6e2c31143224443d16c3a5d1653e17f8436f0dc0c7bff9c0cb5d85a5ecfd6305  note/note-4-15.pdf
43fff76567f40efed9543244e0b823de44f3be805ae565373e052b611ec60d79  checks/check_forms.py
d46de041240d9b2ac0ad2f3e05006af248a732ac710cd6dae78e38c69b1c9da2  outbox/COMMIT-note-4-15.txt
```

| Finding | Decision |
|---|---|
| **Checked · FINDING-001-note-sources.md** | Source quotations and page/equation references pass. Optional pinpoint for dC=F is the text after (3.4). The classical independence hypothesis and the authors’ quantum qualification are both retained. |
| **Checked · FINDING-002-note-locality.md** | The local three-form primitive follows using the specified CJS jet comparison and kinetic resolutions. The independent degree-seven Tor argument, graded signs, ideal membership and BV step support the stated conclusion. |
| **Checked · FINDING-003-note-scope.md** | The pure-graviton argument includes exchange trees and uses injectivity only in the second proof. In the abstract use “every proper BV lift” to distinguish the stationary density from an actual BV cocycle. |

**Checked.** I read the TeX, inspected all four rendered PDF pages, replayed the eight supplied sign checks, and checked the mathematical inputs against the cited release and primary papers. The eight symbolic passes verify the form identities. The released CJS kinetic/jet comparison and the ordinary BV resolution are imported hypotheses for this audit. I did not perform a new independent rebuild of those certificates. The note establishes no intrinsic superspace primitive or global statement. [Souères–Tsimpis, §§3–4.3](https://arxiv.org/pdf/1612.02021v2) · [BBH, §6.4.1](https://arxiv.org/pdf/hep-th/0002245v3#page=43)
