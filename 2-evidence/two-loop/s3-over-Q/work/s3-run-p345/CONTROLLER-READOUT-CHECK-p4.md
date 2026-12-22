# Controller check of the fourth-prime readout (67108777), 30 Nov 2026, 01:45Z

**Readout:** published by the operator into `work/s3-run-p345/p4/` at 01:35Z. The controller saw it at 01:42Z, after a device-bridge outage from about 01:10Z to 01:40Z.
- `READOUT-67108777.json`, sha256 5c433d233f8c78affd504156615fff1aaa974f17db8de8e1aba893f39e3236cd
- `READOUT-67108777.txt`, sha256 1ec4a738e6dee7ea2e3f171a114a4816582f69840ac9247be7d8c45bf9173e67
- `SHA256SUMS-67108777` verified, 6/6 OK.
- Raw `s3_result_67108777.json`: ea30962e1a1aecd73d0223f7c9fa384ca8cdcc25094e3f59942e6033eea6db7d.
- Archive `S3-67108777-o2.tar.gz`: 22af610ccd571881cfd66871092f04d3a092e787acccff24b8aa3691305ed142.
- `RUN-INFO-67108777.json` 695834c9…; `COLLECT-67108777.txt` 94cce12a….

**Readout facts:**
- Package 1.1, prime 67108777, orientation 2 only, complete.
- Shapes 166, 256, 346, 355, 445; 16 hypotheses tested.
- Registered row (eps −1, all five shape signs +): **PASS, conditions satisfied 32 of 32; c = 20840421**. Also b³ = −c = 46268356 (mod p), consistent.
- **Exactly one hypothesis passes.**
- Run:
  - 6720/6720 units, 967,680 canonical placements, 176.9 CPU-hours, 0 worker errors;
  - launched 14:11Z on 28 Nov after the restart;
  - 5 workers in WSL.

**Verdict: the prediction written in advance passes (checked).**
- `CONTROLLER-GO-P4.md` (5a2cef2b…, issued 27 Nov 06:03Z) required exactly this: only the all-plus row passes, 32 of 32, with c = 20840421.
- That is the residue of +9/512 at p₄. Recomputed: 9 · 512⁻¹ ≡ 20840421 (mod 67108777).

**Four-prime reconstruction (controller, scalar c only):**
- CRT of 40501245 (p₁), 22413303 (p₂), 26869742 (p₃) and 20840421 (p₄) gives x = 15964435732822895676053639813383 mod M = 20282360037730328997864673906829.
- 512x − 9 = 403·M exactly.

This scalar reconstruction is a consistency check only. The proof over Q is the four-prime recovery of the 262 numerators (two independent implementations) followed by the exact projection: `proof-over-Q/PROOF-S3-DRAFT.md` §5, steps 1–8. Urs approved, on 29 Nov at 12:22Z, that the controller runs these tonight. The transcripts go to `proof-over-Q/run-p1-p4/`.

Note on paths: the p₄ files are in `s3-run-p345/p4/`, not in `s3-run-p345/` as for p₃. So R4 = `s3-run-p345/p4/s3_result_67108777.json` and F4 = `s3-run-p345/p4/READOUT-67108777.json`.
