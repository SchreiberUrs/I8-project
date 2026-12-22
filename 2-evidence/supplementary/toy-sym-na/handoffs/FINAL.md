# Final handoff — 17 November 2026 UTC

Completed the user's non-abelian continuation in under two hours, so no intermediate two-hour handoff interval elapsed. Public I8/ and the prior toy-sym folder were read only. No helper agents were used.

## Result

TOYSYM-NA.md is verdict first. The rational Ward solve extracts the 19 KS coefficients in its explicitly imported operator basis. The F6 vector is (16/3, -2, 1/6), with overall a^2/t. The complete six-field contact includes the necessary derivative/commutator colour terms. Two 40-row rational systems have rank 25 and give identical coefficients. Independent controls cover 114 rational gauge zeros, 168+168 four-point components, and a non-symmetrized colour-contact witness.

Order three is unobstructed for the pure single-trace F4 branch. The universal Omega^3 cyclic complex has dimensions 22 -> 162 -> 813 and ranks 22,140. The exact five-plane polynomial quotient has middle dimension 160, with two independently checked polynomial relations and ranks 22,138. The complete closed sector is therefore in the attachment image. Rational primitive minors have determinants -2160 (universal) and -12960 (five-plane). The physical-plane controls include 66 nonzero attachment identities and a YM cubic value 2.

## Imported inputs and limits

The operator basis comes from Koerber–Sevrin, not from a new enumeration of all dimension-12 EFT operators. Its solution coefficients are not inputs to the Ward solver. Full ten-dimensional supersymmetric identification uses KS and Howe–Lindström–Wulff.

The BV order-three proof imports CLWY's explicit lower V5 and descendant identities that identify the Q-closed functional space. We compute the complete cyclic-sector exactness, not a table of the particular physical antibracket or an eight-gluon component action. The report explains why the source belongs to that sector and is closed.

The independent alpha'^3 seed is excluded in the integer-beta branch. Its square would be required in a full string alpha'^6 source. This distinction is explicit throughout the report.

## Replay status

Both core verification and the final cold regeneration completed successfully. The cold run recompiles both planar operator tables and regenerates the rational Ward systems, all controls, both cyclic complexes, the isotropic fixtures and the rational primitive maps. Required replay uses Python 3.12.14's standard library; NumPy is only optional for exploratory modular Ward extraction.

Run python -B scripts/replay.py hash, core, or cold. The archive contains first-party report/code/receipts and source provenance; scratch extracts and page images are excluded. No third-party PDFs were saved.

## Strategy reflection

The efficient route was to separate two issues that the phrase “non-symmetrized F6” can conflate: the derivative-free representative and the full local six-field colour vertex. A coefficient-blind Ward solve in the known covariant basis then tested the non-abelian completion without substituting the literature's answer.

At order three, testing exactness of the entire source-containing cyclic sector was stronger and smaller than expanding a single large component source. It was essential to recompute the five-plane quotient: simply reusing the universal 162-dimensional space would miss two identities. Explicit target dimensions in momentum substitutions, integer d-squared checks, and rational primitive maps guard the finite calculation. The superspace-to-physical identification remains a named literature dependency rather than being presented as newly computed.

