# Controller check of the third-prime readout (67108819), 28 Nov 2026, 12:16Z

**Readout (published by the operator at 12:08Z):**
- `READOUT-67108819.json`, sha256 833c7fbf078cf3011d120453e18426a13d479c9519061242e7887e494082b9db
- `READOUT-67108819.txt`, sha256 d97dc2773cf82e3db571dad7ce633c511af8c84901c8e9948841aa0b34875760
- `SHA256SUMS-67108819` verified (6/6 OK). Raw `s3_result_67108819.json` 87db1555…; archive `S3-67108819-o2.tar.gz` c9f04d05….

**Readout facts:**
- Package 1.1, prime 67108819, orientation 2 only, complete. Shapes 166, 256, 346, 355, 445. 16 hypotheses tested.
- Registered row (eps −1, all five shape signs +): **PASS, conditions satisfied 32 of 32; c = 26869742**, b³ = −c = 40239077 (mod p), consistent.
- Exactly one hypothesis passes.
- Run: 6720/6720 units, 0 worker errors.

**Verdict: pass of the prediction written in advance (checked).** CONTROLLER-GO-P4.md (5a2cef2b…, issued 27 Nov 06:03Z) required exactly this: only the all-plus row passes, 32 of 32, c = 26869742, the residue of +9/512 at p₃. Recomputed: 9 · 512⁻¹ ≡ 26869742 (mod 67108819).

**Three-prime reconstruction (controller):**
- CRT of 40501245 (p₁), 22413303 (p₂) and 26869742 (p₃) gives x = 157608800526953084482464 mod M = 302231108126591682603077.
- 512x − 9 = 267·M exactly.

This is still **not** the proof over Q. That needs the fourth prime (67108777, predicted residue 20840421), the four-prime recovery and the exact projection (PROOF-S3-DRAFT.md).

**Fourth prime:** its launcher passed the gate and began the package self-test at 12:13Z. The controller then wrote `work/s3-run-p345/STOP` for a planned computer restart (memory pressure on Urs's machine). The launcher stopped cleanly at 12:13:07Z (status "stopped"; no units yet). After the reboot the controller removes STOP, and the runner relaunches `p4/operator-s3p4.py`.
