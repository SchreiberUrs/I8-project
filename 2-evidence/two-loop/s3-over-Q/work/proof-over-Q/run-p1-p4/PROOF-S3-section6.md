---

## 6. Completion record (30 November 2026)

**Who and when.**
- Run by the controller (under human direction), with Urs's approval of 29 Nov, 12:22Z, to run the final steps overnight.
- Run on Urs's notebook (Claude workspace VM, Python 3.10.12, one core, `nice -n 19`), 30 Nov 2026, 01:43–01:50Z.
- Steps 1–2 were also dry-run at 00:08Z with the same result.
- All outputs are in `work/proof-over-Q/run-p1-p4/`. Driver scripts: `run-proof-s3.sh` (d0cf4904…) and `run-step4b.sh` (92cfb7a8…).

**Collections (L3), all four primes.**

| Prime | `s3_result` SHA-256 | Frozen readout | c residue = 9/512 mod p |
|---|---|---|---|
| p₁ = 67108859 | 9beaf6b8…ad4e | `s3-run/results/readout.txt` | 40501245 |
| p₂ = 67108837 | 51f11d90…8db9 | `s3-run-p2/READOUT-67108837.json` | 22413303 |
| p₃ = 67108819 | 87db1555…e610 | `s3-run-p345/READOUT-67108819.json` | 26869742 |
| p₄ = 67108777 | ea30962e…db7d | `s3-run-p345/p4/READOUT-67108777.json` | 20840421 |

**Steps of §5 and their results** (transcript SHA-256 in `run-p1-p4/TRANSCRIPTS.sha256`):

1. **Seals:** 11 of 11 OK (STEP-1.txt 062557a5…).
2. **Certificate L1:** `four_prime_bound.py` reproduces `FOUR-PRIME-BOUND.json` byte for byte (STEP-2.txt 7101862c…).
3. **Collections:**
   - the four hashes above;
   - `SHA256SUMS-67108819` and `p4/SHA256SUMS-67108777` 6/6 OK each;
   - 6720 of 6720 units at p₃ and p₄;
   - RUN-INFO: package 1.1, orientation 2 (STEP-3.txt fe4d2ca2…).
4. **Frozen readouts:**
   - At p₂ and p₃ the shared package `strategy/agent-B/stages/package-v1.1` reproduces the frozen readouts: only the all-plus row passes, 32 of 32, c ≡ 22413303 and 26869742. OUT-2.json ee73d3aa… and OUT-3.json 833c7fbf… are byte-identical to the published readouts.
   - At p₄ the shared package stops with "no detector for the prime 67108777" (STEP-4.txt 61f02506…). The runner had built that detector in its own sealed package copy (`s3-run-p345/staging/package-v1.1/detector_67108777.npz`, 045c17f6…), not in the shared package.
   - **Step 4b (added by the controller):**
     - the controller rebuilt `detector_67108777.npz` with the package's `make_detector.py` (python-flint 0.9.0, 40 s);
     - the rebuild reports: rank over Q of D(J) 230, detector dimension 32, P = G·c on all 262 tests, the released row kills D(J);
     - all its arrays (M, P, prime, released_row) equal those of the runner's detector;
     - run with the shared package's `readout.py` and this rebuilt detector, the readout is: **exactly one hypothesis passes, the all-plus row, 32 of 32, c = 20840421**;
     - OUT-4.json 5c433d23… is byte-identical to the published `READOUT-67108777.json` (STEP-4b.txt afd3fddb…).
5. **G1 (`consume.py` e436cbfe…), SHARP pair (d = 2417884094545920000, B = 4783217051294004635153056990494)** (STEP-5.txt 50fa6fb3…; SUMMARY-p1-p4.json 32ada281…):
   - **Per prime:** registered read with 0 of 31 conditions failing, and c ≡ 40501245, 22413303, 26869742, 20840421. Each agrees with the frozen readout.
   - **Exchange check at p₁:** both orientations are present there; N(X₁ + X₂) ≡ 0 holds, and so does the two-orientation read.
   - **Lift:** the product of the 4 primes has 104 bits, more than 2·bound = 103 bits. The 262 centred integers D_X(X₂)_r have max |·| = 378580221225987379200 (69 bits).
   - **Exact projection over Q:** c = 9/512 (pivot row 0); 0 of 31 conditions failing; one distinct value of (N·A₂)_i/(N·P)_i over the 32 rows; c reduces to the modular c at every prime.
   - **`VERDICT: lifted; c = 9/512; all 31 conditions hold over Q`**, exit 0.
6. **char0 (`four_prime_bound.py --recover`)**: exit 0; RECOVERED-p1-p4.json f1aa6ca2… (STEP-6.txt 7566786b…).
7. **Agreement of the two recoveries:** 262 and 262 integers, identical: **True** (STEP-7.txt 35411b2d…).
8. **Self-tests of the consumer:** **39 of 39** and **20 of 20** (STEP-8.txt 492b85d3…).

**Scalar consistency (controller, not part of the proof).** CRT of the four c residues gives x = 15964435732822895676053639813383 mod M = 20282360037730328997864673906829, and 512x − 9 = 403·M exactly.

**Additions from `CONTROLLER-NOTES.md`** (27 Nov):
- **L7, independently verified:** audit-parent, `VERIFY-exchange.md` 0b0437c6…, verdict proved.
  - 6,912 canonical placements change representative under the charged exchange, all in shape 355.
  - Independent evaluations of both orientations agree at three non-package primes.
- **T1, strengthened by an independent second implementation:** placement-check, `REPORT-placement-check.md` c0c82ecb….
  - Conventions were sealed before the first comparison (2909a0b1…).
  - The evaluator is exact and rational, and was written from the specification, blind to the package's function bodies.
  - It agrees with the package on all 202 random placements: 211,696 entries at 67108837 and at the non-package prime 60000011.
  - It agrees with production on 5 random second-prime work units: 960 placements and all 1,310 stored orientation-2 entries.
  - Mutation tests catch four planted common-mode errors.
  - Scope, in its own words: a finite sample, not an exhaustive verification of T1.

**Labels after the run.**
- L3: checked at all four primes.
- L4: proved, given L1–L3, and run, with two implementations in agreement.
- L5: checked, by an exact rational computation that could have failed.
- **The theorem N·A₂ = (9/512)·N·P over Q holds, given the trust base T1–T3** (T1: the frozen modular code computes the sums it claims; T2: provenance of the collections; T3: static inputs).
- The corollary N·A = (9/512)·N·P also uses L7.

**Scope reminder (§4).** This is a statement about the released fixture's S3 class equation. Its physical reading (the cancellation of the M-theory target +9/512) remains **conditional**, on:
- CPY α (external);
- the π0–π3 obligations;
- Hypothesis 7;
- the link term;
- the physical measure.

Nothing in this file is public. Publication needs Urs's approval of each edit in `nLab materials/I8/`.
