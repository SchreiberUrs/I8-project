# REPORT — CRT consumer (G1): second prime, addendum

G1 (Opus) wrote this addendum on 27 November 2026, about 00:50Z, under `standby-G1/inbox/ACTIVATE-2.md`. It is sealed separately from `REPORT-crt-consumer.md` (0e638ff5…21f1) and from `REPORT-crt-consumer-followup1.md` (017e1879…8db4).

**Labels.** *proved* / *checked* / *reported* / *forecast* / *heuristic* / *conditional* / *open*.

**Program.** `consume.py`, **SHA-256 `e436cbfe8a56acc553a50e00f1db913149107739f6d29dd1357bc01b5f99d762`**. This is the sealed version, unchanged. It was rechecked before the run and is recorded in each transcript.

## 1. Verdict

**ADDENDUM-05, outcome (a), at the second prime** *(checked: G1)*.

- The registered read is A₂ = Σ_s X_s[2]/4, with all five shape signs +, orientation 2, at p₂ = 67108837.
- **0 of 31 conditions fail.** **c ≡ 22413303 (mod p₂)**, which is the registered prediction (the residue of +9/512). Then b³ = −c ≡ 44695534.
- This agrees with the frozen readout `s3-run-p2/results/READOUT-67108837.json`: "passing_hypotheses": 1, eps −1, all signs +1, "c": 22413303.

**First prime, repeated in the same run.**

- c ≡ 40501245 (mod 67108859), 0 of 31 failing, the same value as the frozen `s3-run/results/readout.txt`.
- N(X₁+X₂) ≡ 0, and the raw even sum is zero on all rows.

**Vector theorem over Q: modulus insufficient** *(checked)*.

- Two primes give M = 4503597479886983 (52 bits).
- With the OLD pair, 2·bound has 127 bits; with the SHARP pair, 2B has 103 bits.
- The program therefore stops after the modular checks, as specified. **No statement over Q follows from this run.**

**Scalar two-prime reconstruction (ADDENDUM-05)** *(checked: G1)*.

- CRT(40501245 mod p₁, 22413303 mod p₂) = 2401332250017864 mod 4503597479886983, with B = ⌊√((M−1)/2)⌋ = 47453121.
- The bounded rational reconstruction gives **9/512 as the unique candidate** with |n|, d ≤ B. Uniqueness holds because 2B² < M *(proved, elementary; as in ADDENDUM-05)*.
- These are the numbers registered in ADDENDUM-05.
- *(heuristic / open)* This is a statement about the residues only. Two congruences do not establish the rational value or the 31 rational identities. For that, the true height of c would have to be bounded by B, and that is much stronger than the proved bounds (REPORT-char0 §4).

## 2. Inputs

| Input | SHA-256 / content | Label |
|---|---|---|
| p₂ collection `s3-run-p2/results/s3_result.json` | `51f11d90b7380ed9e1a757524f4df9b828124789dfe93e37bed9d5682afc8db9`, equal to `s3-run-p2/STATE.json` "s3_result_sha256" (status "done", 6720/6720 units, 0 worker errors, 00:30:18Z). Keys: prime 67108837, mode s3, package 1.1, orientations [2], complete true, five shapes. The orientation-1 slot is zero (consume.py's validation requires this for an undeclared orientation) | checked (hash and validation); the unit coverage and package manifest are reported (runner/controller) |
| `RUN-INFO.json` | {"mode": "s3", "prime": 67108837, "package_version": "1.1", "orientations": [2]} | checked (read) |
| frozen readout p₂ | `results/READOUT-67108837.json` `ee73d3aa…ac80`, byte-identical to the top-level copy. Text: `results/readout.txt` `6408b21d…937c` ("exactly one hypothesis passes") | checked (read) |
| p₁ collection and readout | `s3-run/results/s3_result.json` `9beaf6b8…ad4e`; `readout.txt` `7e771d8b…8eb5` | checked |
| static inputs (P, detector, ℓ) | as in REPORT-crt-consumer.md; the hashes were rechecked in this run; the rational detector was rechecked at all three package primes | checked |

**Location.** ACTIVATE-2 named `work/s3-run-p2/s3_result.json`. The collection was published as `work/s3-run-p2/results/s3_result.json`. G1 used the file in `results/`, identified by the hash in the run's STATE.json.

## 3. Transcripts

| Run | Pair | Transcript (outbox/) | SHA-256 |
|---|---|---|---|
| {p₁, p₂} | OLD (D_X, 53249157199923447662626928276275200000), REPORT-char0 | TRANSCRIPT-p1p2-OLD.txt; SUMMARY-p1p2-OLD.json | c152406933d435e42fde664a55a7999861d182578670b511f0583021c22b37f1; 65bbd91ed7614e4675dd8581c0a55122f82b910b0f0c69f0f2772d5dea73afd7 |
| {p₁, p₂} | SHARP (2417884094545920000, 4783217051294004635153056990494), FOLLOWUP-001, reported | TRANSCRIPT-p1p2-SHARP.txt; SUMMARY-p1p2-SHARP.json | 2d1ae14f6008ce4d3ec055b603aeadf351f255857dee66433f807a15d5fa9c57; 51fa5826ff055c53f9df8840ff81ac7b2e2f7eaaff201a3f50c77cfd18875d75 |

Both runs give identical modular results and the same scalar candidate. Only the declared sufficiency threshold differs between them.

## 4. What remains for the proof over Q

These are forecasts and statements of what is still open.

- **SHARP pair (reported, under audit by audit-parent):** two more orientation-2 collections at 67108819 and 67108777 would make the four primes of FOLLOWUP-001 sufficient (2B < M₄). `consume.py` would then lift and decide c and the 31 conditions over Q.
- **OLD pair:** three more collections would be needed, five primes in total.
- **Orientation:** the registered two-orientation read additionally needs N(X₁+X₂) = 0 over Q. This was checked at p₁ only (mod p₁). Orientation 2 alone cannot test it. That is ADDENDUM-05's "conditional · orientation".

**Not affected:** premises π0–π3, the link term and the physical measure. CPY's α is an external input and plays no role in this program.

## 5. Independence and budget

- **Not opened:** `work/char0/*.py`, `work/char0/classical-work/`, `work/audit-parent/`. G1 did not read `s3-run-p2/CONTROLLER-READOUT-CHECK.md` before sealing. No `list_triggers` call.
- **CPU:** about 3 CPU-minutes in total for this role, one core, nice 19.
