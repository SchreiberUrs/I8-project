# Controller check of the second-prime readout (67108837), 27 Nov 2026, 00:30Z

**Readout (published by the operator at 00:21Z):**
- `READOUT-67108837.json`, sha256 ee73d3aa5de603381f64350e2af3b347db310f0eec03c6df4790c6f66ca9ac80
- `READOUT-67108837.txt`, sha256 6408b21dc7f53eb356ef56287a46c965f4d111b5ad032f17000609d9f360937c

Readout facts:
- Package 1.1, prime 67108837, orientation 2 only, complete. Shapes 166, 256, 346, 355, 445. 16 hypotheses tested.
- Registered row (eps −1, all five shape signs +): **PASS, conditions satisfied 32 of 32; c = 22413303, b³ = −c = 44695534 (mod p)**.
- Exactly one hypothesis passes. JSON: passing_hypotheses 1, signs all +1, c 22413303.
- Run: 6720/6720 units, 0 worker errors (STATE.json).

**Verdict under PREREGISTRATION-S3-ADDENDUM-05: (a), checked.** All 31 conditions pass, and c ≡ 22413303 is the registered prediction, the residue of +9/512 at p₂. This is a pass of a prediction registered on 25 Nov, before this readout.

**Two-prime reconstruction (ADDENDUM-05, recomputed by the controller):**
- CRT of 40501245 mod 67108859 and 22413303 mod 67108837 gives x = 2401332250017864 mod M = 4503597479886983.
- 512x − 9 = 273M exactly.
- So 9/512 is the unique reduced fraction with |n|, d ≤ B = 47453121 having these residues.

**What this is and is not:**
- It is:
  - a second-prime pass of the registered form and of the predicted residue;
  - checked: the registered read is proportional to P at two primes with the same rational coefficient 9/512.
- It is not yet the proof over Q. That needs the bounded CRT of the raw rows at four primes: the four-prime bound is proved and verified (char0 4dbca223…, audit-parent 600a5b49…), and primes 3 (running next) and 4 are still to come.
- Physical cancellation stays conditional on:
  - CPY α (external);
  - π0–π3, Hypothesis 7 and the link term;
  - the physical measure;
  - the post-hoc status of the target magnitude, now supported by the twice-checked physical reads (audit-units/COMPARISON-physical-reads.md).

**Pending:**
- The operator's publication of collect.txt and s3_result.json. Units were still being copied at 00:30Z.
- The p3 gate.
- G1's independent consumer run on {p1, p2} (REPORT-crt-consumer-p2.md).

## Update 00:52Z

- The operator finished at 00:30:18Z (status done, 6720/6720, 0 errors). It published collect.txt, readout.txt and `results/s3_result.json`; the controller recomputed sha256 51f11d90b7380ed9e1a757524f4df9b828124789dfe93e37bed9d5682afc8db9, equal to STATE.json.
- **Independent confirmation:** G1's own consumer (`crt-consumer-G1/consume.py` e436cbfe…, written blind to char0's code) on the raw collection. Its report is `REPORT-crt-consumer-p2.md`, 8ffc2fd29e3c1e9a38d90b4f52e68f28c5a7a98aabf0c86ade3bd383af7cc8ba, seal verified. It finds:
  - at p₂, 0 of 31 conditions fail and c ≡ 22413303, equal to the frozen readout;
  - at p₁, c ≡ 40501245, 0 failing, N(X₁+X₂) ≡ 0;
  - the scalar CRT gives the unique candidate 9/512;
  - the vector theorem over Q: modulus insufficient at two primes, as expected.
- **Third prime:** the gate passed at 00:32:12Z, the staging inventory was verified, and the self-test at 67108819 passed. The run started at 00:34:27Z with five workers; ETA about 28 h.
