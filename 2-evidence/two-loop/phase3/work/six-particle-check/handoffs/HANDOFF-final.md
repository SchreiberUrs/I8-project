# Final handoff — 19 November 2026

The normalization-free six-particle check passes. The complete report is [SIX-PARTICLE-CHECK.md](../SIX-PARTICLE-CHECK.md). Both residuals are nonzero. The classical and hard-circle calculations require the same pure IIB contact multiplier, 3/16384 in the report's unit-state conventions. An independent maximal-charge string measurement still has to fix its physical value.

The offline command `python -B replay.py` completed with exit code zero, verified the pinned inputs, and reproduced [the exact receipt](../exact-results.json). Its SHA-256 is `7588dc318b10bd2d6aff01379cfd076091386cd3ce5c4d7c78b4754fe1fc48ff`. The report SHA-256 is `8b36ed807a221817d4bc63aa94f7be5d86aaf31a6c7cf60640ffb7beef8f5d42`.

## Strategy reflection

The external flavour occupations remove every massless residue in this component. That makes it possible to compute two cubic coefficients instead of reconstructing the entire six-state tensor. The hard result then reduces to a scalar hexagon moment. For the classical and IIB results, one linear combination of cubic coefficients removes the unique local 720 representation. The remaining normal-rotation equations use lower-point measurements. Direct six-point tree data, an alternate classical sewing, and unordered worldline integration check the three parts independently.

The calculation and verification finished before the first two-hour handoff interval.
