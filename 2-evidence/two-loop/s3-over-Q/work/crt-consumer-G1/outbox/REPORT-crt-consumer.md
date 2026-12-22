# REPORT — independent CRT / projection consumer (G1)

Standby agent G1 (Opus) wrote this on 26 November 2026, 19:10Z–19:25Z, under `standby-G1/inbox/ACTIVATE-2.md`. It is a second implementation of the last step of the S3 proof over Q. It was written from the specification only. **char0's code was not opened**: neither `work/char0/*.py` nor `work/char0/classical-work/`. `work/audit-parent/` was not opened either.

**Labels.** *proved* / *checked* / *reported* / *forecast* / *heuristic* / *conditional* / *open*.

**Program.** `work/crt-consumer-G1/consume.py`, **SHA-256 `e436cbfe8a56acc553a50e00f1db913149107739f6d29dd1357bc01b5f99d762`**. It needs Python 3.8+ and uses only integers and fractions; numpy is used only to load the package's `.npz` detectors.

    python3 -I -B consume.py [--frozen P=FILE ...] [--expect-c P=R ...] [--bound B] [--dx D] [--json OUT] RESULT.json ...
    python3 -I -B consume.py --selftest

## 1. What the program does (spec → implementation)

| Step | Specification (source) | Implementation |
|---|---|---|
| inputs | rational P; detector N = primitive(u_i ℓ); D_X; orientation-2 bound (REPORT-char0 §§1–3) | P = `audit-twisted/replay/d9/d9-mixed-result.json` "physical_rows". u_i = `fixture-detector.json` "u_basis_primitive". ℓ = `morning-affine-tests.json.gz` rows[].coeff. The SHA-256 of each input is checked against REPORT-char0's table. D_X = 15559084148402995200000 and bound = 53249157199923447662626928276275200000 are defaults; both can be overridden (`--dx`, `--bound`) |
| detector checks | N fixed across primes, rank 32, kills D(J) | (i) For each of the 32 rows: the stored pivot-normalised basis is proportional to the primitive one, and λ·g·(n_k·P) equals the stored exact value on P. (ii) At each package prime 67108859, 67108837, 67108819: N has rank 32 mod p, N·M_p ≡ 0 for the package's `detector_p.npz`, and P mod p equals the package column |
| per prime | registered read A₂ = Σ_s X_s[2]/4 with all five shape signs +; c from the first nonzero coordinate of N·P; the other 31 tested (ADDENDUM-05) | First validates the collection: keys; mode `s3`; complete; prime in (6·10⁷, 2²⁶) and prime by deterministic Miller–Rabin; exactly the five shapes; [2][262] residues in [0, p); orientation 2 declared; an undeclared orientation slot must be zero. Then computes c and the failing conditions mod p, and compares c with the frozen readout's c. That is the readout.py `--json` summary, or its text output (registered line). With both orientations it also reports N(X₁+X₂) mod p and the two-orientation read |
| duplicates | — | the same prime twice is accepted only with identical orientation-2 residues |
| across primes | if Π p > 2·bound: centred CRT lift of D_X·(X₂)_r, divide by D_X, apply N exactly, report c and the 31 conditions; otherwise "modulus insufficient" (REPORT-char0 §4) | Implemented as specified. A lifted value with absolute value above the declared bound is a failure. Exact: a = N·(D_X X₂) as integers; c = a₀/(4D_X·(N·P)₀). The 31 conditions are a_i/(4D_X) = c·(N·P)_i for i ≠ 0. It also checks that c reduces to the modular c at every prime and that the 32 row ratios coincide. With an insufficient modulus and ≥ 2 primes, it reports the bounded rational reconstruction of the scalar c (ADDENDUM-05: B = ⌊√((M−1)/2)⌋, 2B² < M) |

**Independence of method.** These are *reported* properties of the two implementations.

- The inputs are the same as char0's: same archive files and same mathematical recipe for N. Independence is in the code only.
- The pivot differs. G1 uses detector row 0, the first nonzero coordinate of N·P as in ADDENDUM-05. char0 uses row 22.
- The verdict does not depend on the pivot. Proportionality is tested on all 31 other rows, and the row ratios are compared on all 32 *(proved, elementary)*.

## 2. Results

**First prime, registered read** *(checked: G1)* — `outbox/TRANSCRIPT-p1.txt`:

- Input `s3-run/results/s3_result.json` has SHA-256 9beaf6b8…ad4e, the same as `s3_result.sha256`.
- c ≡ **40501245** mod 67108859, with **0 of 31 conditions failing**.
- It agrees with the frozen readout `s3-run/results/readout.txt` (SHA-256 7e771d8b…8eb5, the readout-text hash in TWISTED-STATUS-ADDENDUM-02). Its registered line is "eps −1, signs all +: PASS, c = 40501245".
- Both orientations are present. N(X₁+X₂) ≡ 0 holds, and the raw even sum is zero on all 262 rows. The two-orientation read (X₂−X₁)/8 gives the same c with 0 failures.
- Modulus: 26 bits ≤ 2·bound (127 bits), so the verdict is **modulus insufficient**, as it must be for one prime.

**Detector** *(checked: G1)*:

- 32 × 262 integer rows; the largest row L1 norm is 2282 bits, as REPORT-char0 §3 states.
- N·P has 32 nonzero entries. P has denominator LCM 10 and max |P_r| = 2050952/5, as REPORT-char0 §1 states.
- All 32 stored exact values on P are reproduced.
- Rank 32 and N·M_p ≡ 0 hold at all three package primes, and P mod p equals the package column at each.

**Self-tests: 39 of 39 as required** *(checked: G1)* — `outbox/TRANSCRIPT-selftest.txt`, seed 20261126, 25 s. The run covers:

- **T1, the first prime.** As above.
- **T2, synthetic rational vectors with known denominators inside the bound.**
  - X₂ = 4cP for c ∈ {9/512, −1/3, 72, 0, −7/2048}, reduced at 5, 6, 7, 5 and 5 random primes in (6·10⁷, 2²⁶) and split at random over the five shapes: exact recovery of c and of all 262 integers D_X X₂.
  - Three random integer vectors with |·| ≤ bound: the lift is exact, and proportionality fails loudly at the first prime.
  - 9/512·P with 1/D_X added at one row: fails at the modular step.
  - With the modular gate switched off, the exact projection over Q finds the failure itself, both for that vector and for a random one. With the gate off, 9/512·P still gives 9/512 and 31 conditions.
- **T3, corrupted inputs.** Each of these fails loudly:
  - a flipped residue (p1, and one of five synthetic primes);
  - p1 residues labelled 67108837;
  - a composite "prime";
  - a prime outside the range;
  - a missing shape;
  - `complete: false`;
  - orientations declared [1] only;
  - orientations swapped, where c comes out as −c = 26607614 and disagrees with the frozen readout;
  - a nonzero undeclared orientation slot;
  - a residue out of range;
  - one prime supplied twice with different residues;
  - an expected residue off by one;
  - a missing frozen readout.
- **T4, the bound edge.**
  - Values ±(M−1)/2 lift exactly. A declared bound (M−1)/2 passes and (M+1)/2 gives "modulus insufficient".
  - A declared bound equal to max|D_X X₂| passes; one less is a loud failure.
  - Four package-size primes give 104 bits < 127: insufficient.
  - The five smallest primes above 6·10⁷ give 130 bits > 127: lifted, c = 9/512.
- **T5, ADDENDUM-05.** The program reproduces the addendum's numbers: CRT(40501245, 22413303) = 2401332250017864 mod 4503597479886983, B = 47453121, unique candidate 9/512, and 512x − 9 = 273M. As a control, residues of 72 at both primes reconstruct to 72.

## 3. What this does and does not establish

- **Established** *(checked)*:
  - The program implements the specification.
  - It reproduces the first-prime modular readout from an independently built rational detector.
  - It recovers planted rationals exactly, fails loudly on every corruption tested, and switches correctly at the bound.
- **Not established** *(open)*:
  - The proof over Q itself needs collections at enough primes, with Π p > 2·bound (five primes above 6·10⁷).
  - The bound and D_X are char0's *(reported: REPORT-char0 §§1–2)*; G1 did not re-derive them.
  - The synthetic tests cannot place a vector in ker N within the bound, so the proportional-plus-kernel case is tested only through N's own checks: rank, N·M_p ≡ 0 at three primes, and the stored values on P.
- **External input.** CPY's α plays no role in this program.

## 4. Second prime

The p2 collection was not yet published at writing. `s3-run-p2/STATE.json` at 19:07Z showed 84.3% done with 7.6 h remaining, so completion is forecast near 02:45Z, later than the 23:30Z expected in ACTIVATE-2 *(forecast)*. When it appears, G1 will:

1. obtain the frozen readout's result at p2, either the run's own readout file or a run of the frozen `readout.py --json` into this folder;
2. run `consume.py` on {p1, p2};
3. seal the result separately as `REPORT-crt-consumer-p2.md`.

## 5. Files and budget

- `outbox/`:
  - TRANSCRIPT-selftest.txt (b048d96b39b08b45c4afccd3c7e92e25113d768eee7ba7b7f1fc3f912ed9b755)
  - TRANSCRIPT-p1.txt (6fdf906292172e07491fd95f5bbf1e83ae8926a6dbb6590936eb215331c93136)
  - SUMMARY-p1.json (77d86589b1a4e42021a3f39bbd26f308ce3c827309e33f701c37eab0bff93a71)
  - `old-draft-transcript-v0.txt`: a self-test of an earlier draft (SHA-256 71d2d989…), 36/36, before three exact-path tests were added. It is superseded and kept only because deletion is not permitted in this folder.
- **CPU:** under 2 CPU-minutes so far, one core, nice 19.
- **Not opened:** char0's code (`work/char0/*.py`, `work/char0/classical-work/`), `work/audit-parent/`, and the four folders blinded in the earlier role. No `list_triggers` call.
