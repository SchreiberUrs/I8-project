# Handoff — 19 Nov 2026, ~17:00Z (auditor, G3a)

Status: bridge to the user's computer dropped at ~16:32Z, after the input snapshot.

Done:
- Snapshot of paper-3 sources/PDF, CLAIMS.yaml, REPORT-B-0002 into `inputs/` with `inputs/SNAPSHOT-SHA256.txt` (16:31Z).
- Read GATE-A2.md, TWO-LOOP-STAGE1.md, REPORT-B-0002.md.
- G3a.1 independent exact script `scripts/g3a1_normalization_check.py` (sympy): all of N1–N12 pass
  (442368, 28311552, α=π²ℓ_P⁶/96, ħ-form, BDDPR h₂, Q=160875A, 3/10, GPW a, HLS↔GPW agreement of
  the C∧X coefficient in sign and size, IIA one-loop lift = GGV matching, μ=−2, K₄=32, Stage-1 b).
- Literature verified directly: CPY 1804.00949v3 eqs (1.1)–(1.3) and fn 9; GPW 1412.5073v1 eqs (2.1),(2.2),(2.4),(2.7);
  HLS 0810.2685 eqs (2.2),(2.9)–(2.11),(2.15) incl. fn 1 (relative GS/CS sign positive); BDDPR hep-th/9802162 eqs (2.1),(2.14),(4.3);
  GGV hep-th/9706175 eqs (2),(14) (C=π/3 ⇒ 2π²/3 = 4ζ(2)). GGV/RT give no absolute κ₁₁ coefficient themselves;
  the absolute value enters via the IIA one-loop/tree ratio + Gross–Witten tree coefficient.
- Arithmetic of the six-particle combination: 105·(−8817044628825/57344) + 132255669432375/8192 = 0 exactly
  (because 57344 = 7·8192 and 15·8817044628825 = 132255669432375).

Next: replays of REPLAY-GATE-A2.py and loop B replay_B2.py (copies), CLAIMS.yaml entries, paper-3 §§1.3/4.3/4.4/8.5,
CHI9/CHI9-SEVEN, six-particle and follow-up replays.
