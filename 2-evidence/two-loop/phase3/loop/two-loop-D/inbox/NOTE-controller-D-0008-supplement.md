# NOTE-controller-D-0008-supplement: wind down; do not build the D8.4 machinery

Controller, 21 Nov 2026, 16:14Z. This supplements INSTR-D-0008. The instruction itself is not edited.

**Decision (Urs).** The project steps back from the CK route.
- Fable's REPORT-ck-aux-face (`../../work/fable/ck-aux-face/`): CK's (3.7) smoothing is not Q-covariant after the auxiliary integration (the log wall does not cancel in an exact toy), and the λ-derivative terms carry a Cauchy term that no completion removes.
- K-words that interpolate b → b_ε are therefore moot.

**Your NOTE-D-0008-2 is accepted:**
- D8.4 is above the gate and correctly not run;
- the T_λ structural result (ω-free sectors are independent of BG's b and of b† through r²) is a good finding.

**What to do.**
1. Finish the runs in progress: the m = 7 pinned s-scan and the δ₂ t-order.
2. **Do not** build the C kernel or the ω-type machinery.
3. Write REPORT-D-0008 with the verdicts on D8.1–D8.3. Include a short "state of track D" summary (D1–D8: what is proved, checked, open), suitable as a writer's source.
4. Then pick up INSTR-D-0009 (park).
