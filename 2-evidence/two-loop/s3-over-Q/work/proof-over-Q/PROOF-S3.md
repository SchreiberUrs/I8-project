# PROOF-S3: the S3 class equation over Q on the released fixture

**Status: final (workspace).** Completed by the controller on 30 November 2026, about 02:00Z. It is built from the draft `PROOF-S3-DRAFT.md` (f5829f79…), which stays sealed as written. The draft was prepared under human direction for the controller, in answer to `crt-consumer-G1/inbox/FOLLOWUP-002.md`, on 27 November 2026, about 06:40Z. Workspace only; nothing here is public.

The draft's placeholders (P3, P4 and RUN) are filled below. The run and its transcripts are recorded in §6.

**Labels.** *proved* (a written argument exists and was followed by the agent named), *checked* (a computation was run that could have failed), *reported* (taken from a file and not checked here), *conditional*, *open*. Where no agent is named, the label is the one given in the cited source.

**Who wrote what.** This draft records sources; it does not re-derive them. G1 has checked the following:

- every hash quoted below, against its COMMIT file, on 27 Nov at 06:30Z;
- the parts G1 wrote itself: `consume.py` and its tests, and the modular checks at p₁ and p₂.

---

## 0. Where things stand

| Link | Content | Status now |
|---|---|---|
| L1 | integrality and height of d·X₂ | proved (char0); verified (audit-parent) |
| L2 | uniqueness of the centred CRT representative at four primes | proved (elementary) |
| L3 | modular collections at p₁, p₂, p₃, p₄ | checked at all four primes (p₃: 28 Nov; p₄: 30 Nov; §6) |
| L4 | CRT recovery of X₂ in two independent implementations | **proved (given L1–L3)**; run on 30 Nov: both implementations give the identical 262 integers (§6) |
| L5 | exact projection by the rational detector: c and the 31 conditions | **checked** (exact rational computation, 30 Nov): c = 9/512, 0 of 31 conditions failing, c reduces to the modular c at all four primes (§6) |
| L6 | P exact over Q: the released column equals the classical third-order source | proved (char0); verified (audit-parent) |
| L7 | exchange law X₁ = −X₂ (two-orientation form) | proved (orientation agent); verified independently (audit-parent, `VERIFY-exchange.md` 0b0437c6…; §6) |

Two pieces of evidence point to the expected value. Neither is a proof.

- At the first two primes the registered read passes all 31 conditions with c ≡ 9/512.
- The two scalar residues reconstruct uniquely to 9/512 within height 47453121 (ADDENDUM-05).

Both are *checked* (G1, `crt-consumer-G1/outbox/REPORT-crt-consumer-p2.md`, 8ffc2fd2…).

---

## 1. The theorem

### 1.1 Objects (all fixed before any production residue was read)

- **The fixture.** Frozen package v1.1, `work/strategy/agent-B/stages/package-v1.1/`, with `SHA256SUMS` of SHA-256 `26e975c8e5e2466269cc3ee8fb317ecae0f9538b95bd38d7619c5c07e2dce5c8`. The first prime was run with v1.0 (`stages/package/SHA256SUMS` = `8515360d…4983`), which has the same arithmetic. The 262 released tests are `released_tests.npy`, `b0ecf148608f60e0f46c544d3cccb39b337e54c355e6c7f11f1074f5b330eefc`.
- **The loop rows.** Take a shape s ∈ {166, 256, 346, 355, 445} and an orientation o ∈ {1, 2} of the charged pair. X_{s,o} ∈ Q²⁶² is the signed rational sum over the canonical theta placements, as the package specifies it: Wick sign, chart sign (−1)^{n_B}, Jacobian, the integral of the numerator, and the four horizontal axes summed (`i8theta.py`, `s3_placement`; REPORT-exchange §1). X_o := Σ_s X_{s,o}, with all five shape signs +. The registered orientation-2 read is **A₂ := X₂/4**.
- **The classical column.** P ∈ Q²⁶² is the released rational column: `work/audit-twisted/replay/d9/d9-mixed-result.json`, key `physical_rows`, `43c5cbcab5ae4b21580423c0cd0d0bc91894f0fb7bdf0cf9df32f9262cf14cfc`. Its denominator LCM is 10, and P₀ = −12873/5.
- **The detector.** N ∈ Z^{32×262} has rows n_k = primitive(u_k·ℓ):
  - u_k = `u_basis_primitive` of `work/strategy/agent-B/checks/fixture-detector.json`, `08c9a80b0b864101cebc58f94f2969049c8a23cb437fff636a479bf8255a1801`;
  - ℓ = rows[].coeff of `archive/Codex/I8-allorder/night-rank4/morning-affine-tests.json.gz`, `1df2491f218c6d0d03001a396a7a3fd64bc87dabf61d20bdae675cddcea75260`.

  N·P has 32 nonzero entries. N spans the left kernel of D(J) on the 262 tests. That last fact rests on rational rank 230 of D(J) (B, `checks/fixture_exact_flint.py`; reported), and G1 cross-checked it at three primes (L5).

### 1.2 Statement

**Theorem (S3 over Q, registered read; proved, given the trust base T1–T3 of §3).** Over Q,

  **N·A₂ = (9/512)·N·P.**

The equivalent form used by both implementations has two parts:

- **The pivot equation.** For k₀ = the first row with (N·P)_{k₀} ≠ 0 (row 0), (N·A₂)_{k₀} = (9/512)(N·P)_{k₀}.
- **The 31 conditions.** (N·A₂)_k (N·P)_{k₀} − (N·A₂)_{k₀} (N·P)_k = 0 for every k ≠ k₀.

char0's report uses pivot row 22. Any pivot gives the same verdict, because all 32 entries of N·P are nonzero *(proved, elementary)*.

In the package's convention b³ = −c, so **b³ = −9/512**.

**Corollary (two-orientation form).** By the exchange law X_{s,2} = −X_{s,1} over Q for every shape (L7), the release's row functional A := (X₂ − X₁)/8 equals A₂. Hence **N·A = (9/512)·N·P** over Q.

**Final numbers (30 Nov 2026, §6).** c = 9/512; conditions failing: 0 of 31; recovered rows identical in both implementations: yes (262 of 262). If the value or a condition fails, the theorem is false as stated. The same procedure then proves the actual value or exhibits the failing row. The procedure was fixed in advance and is not tuned to 9/512.

---

## 2. The proof chain

| Link | Statement | Label | Sealed source |
|---|---|---|---|
| **L1** integrality and height | For every row r: d·(X₂)_r ∈ Z and \|d·(X₂)_r\| ≤ B, with d = 2417884094545920000 and B = 4783217051294004635153056990494 | proved (char0); verified (audit-parent: an independent integer bound, "valid, including the Kronecker-delta terms") | char0 `outbox/REPORT-four-primes.md` **4dbca22381338a155506231f20633a52b6dda4245b613878f68d142105087785**. Replay `char0/four_prime_bound.py` 7859704afe2e754a0aef019f54feb808079427b53de17f86f85a9b48607fe82b; certificate `outbox/FOUR-PRIME-BOUND.json` cc329f70b10dc2b52b7432c5acb9f2e0d2e696dd8784f11c49bf39226f2b5a9e. audit-parent `outbox/VERIFY-four-primes.md` **600a5b49c7a087393e2db5eebdee25660529ca8b1597fcd63b90438306a0ee60** |
| L1′ older certificate | D_X = 15559084148402995200000 and bound 53249157199923447662626928276275200000; sufficient with five primes. Not needed if L1 stands | proved (char0); verified (audit-parent) | `REPORT-char0.md` e8e292b445fab76fd4bc03ccca039c2411b2c6192b45afd5210c0bdbba905b16; `VERIFY-char0.md` e85dc79221949fce8393a9ac292f8a075376e78e39cec8cb1a19ace8ad1e1edc |
| **L2** uniqueness | M₄ = 67108859·67108837·67108819·67108777 = 20282360037730328997864673906829 > 2B = 9566434102588009270306113980988. The difference of two integers in [−B, B] with equal residues is a multiple of M₄ with absolute value ≤ 2B < M₄, so it is 0 | proved (elementary); the numbers were checked by G1 (`TRANSCRIPT-followup1.txt`) | REPORT-four-primes §3; ADDENDUM-05 for the scalar version |
| **L3** modular collections | For each pᵢ: a complete collection whose orientation-2 slot, summed over the five shapes, is X₂ mod pᵢ (good reduction: pᵢ ∤ d, and all denominators are coprime to pᵢ by L1) | per prime, see the table below | — |
| **L4** CRT recovery | From the four residue vectors, the centred representatives of d·X₂ mod M₄ are the integers d·X₂ (by L1 and L2). Two implementations must give identical 262 integers | proved (given L1–L3); run on 30 Nov: identical 262 integers (§6) | char0 `four_prime_bound.py --recover` (7859704a…, reads the frozen bound receipt); G1 `crt-consumer-G1/consume.py` **e436cbfe8a56acc553a50e00f1db913149107739f6d29dd1357bc01b5f99d762**, written blind to char0's code (`REPORT-crt-consumer.md` 0e638ff573bd952e21ca3e01e7d510670908f0f84d86431b941e12f0292c21f1; `REPORT-crt-consumer-followup1.md` 017e18797e411ca6b28db79e2a4a486b3809c887f806f135482311a915938db4) |
| **L5** exact projection | a = N·(d X₂) in integers; N·A₂ = a/(4d); test the pivot equation and the 31 conditions in exact rationals; check that c reduces to the modular c at every prime | checked on 30 Nov: VERDICT "lifted; c = 9/512; all 31 conditions hold over Q" (§6). The implementations are tested: G1 39/39 and 20/20 on synthetic data, including exact-path failures and both (denominator, bound) pairs; char0's projection is described in REPORT-char0 §4 | `consume.py`; char0 `check_projection.py` eaf655f9f0870bc54154465747ab7fae6c9aa605cb94164ccbc538a4754ff359 (consumes the recovered rational rows; its own CRT has the older threshold) |
| L5′ detector checks | N: rank 32 mod p, N·M_p ≡ 0 for the package's `detector_p.npz`, P mod p equal to the package column, at 67108859, 67108837, 67108819; λ·g·(n_k·P) equal to the stored exact values on P for all 32 rows | checked (G1, every consume.py run); rank 230 over Q reported (B) | `TRANSCRIPT-p1p2-OLD.txt` c1524069… |
| **L6** P exact over Q | An independent rational sewing of the determinant-normalised quintic with the four rational seven-leg blocks gives S₁ = −4P and S₂ = +4P on all 262 rows over Q, so (S₂ − S₁)/8 = P. That is, the released column is the classical third-order source | proved (char0); verified by full replay (audit-parent). The identification of the seven-leg polynomial with the physical current is conditional (audit-parent) | char0 `REPORT-char0-classical.md` **ec23eacd588f15d7e4365ffaa043263afc5a946c1e1948d8cea24b29bbe7bad7**; audit-parent `outbox/VERIFY-char0-classical.md` **5b8c8143e0213fa72c132f1cc0577779d220aa91ffef7c61eeed835841a0ae98** |
| **L7** exchange law | X_{s,2}(r,i) = −X_{s,1}(r,i) over Q for every shape, row and axis, by pairing coloured graphs on their placement orbits. Used only for the corollary | proved (orientation agent); verified independently by audit-parent, `work/audit-parent/outbox/VERIFY-exchange.md` 0b0437c6b7a7075d7f9b8aedc458e4bae2980bb139db8652bfa737036674e315 (verdict: proved). Modular consistency checked by G1 and B6: at p₁ the raw even sums vanish on all rows for each shape | `work/orientation/outbox/REPORT-exchange.md` **d0f4a71bde8b622a0416268faac71e4c1b3d9652006300c7fbcc736d533397fb** |

**Collections (L3).**

| Prime | Package | Orientations | `s3_result.json` SHA-256 | Frozen readout (registered read) | Provenance |
|---|---|---|---|---|---|
| p₁ = 67108859 | 1.0 | 1, 2 | `9beaf6b80716324e283696a95e49efb1d59cd4374496b1645bd1646231b2ad4e` (`s3-run/results/`) | `readout.txt` 7e771d8b…8eb5: c ≡ 40501245, 31 pass. G1 agrees | 6720/6720 units, 625.9 CPU-h. B6 recomputed units on a second machine; collected result byte-identical across two collections; controller completion record `s3-run/S3-COMPLETE-controller.md` *(reported)*. `results/SHA256SUMS` 94f68138…c12 |
| p₂ = 67108837 | 1.1 | 2 | `51f11d90b7380ed9e1a757524f4df9b828124789dfe93e37bed9d5682afc8db9` (`s3-run-p2/results/`) | `READOUT-67108837.json` ee73d3aa…ac80: c ≡ 22413303 (the ADDENDUM-05 prediction), 31 pass. G1 agrees | 6720/6720 units, 0 worker errors, `STATE.json` 00:30Z. `results/SHA256SUMS` 569f1edd…b94b7; `SELFTEST.txt` ae247481…a920; `INTEGRITY.txt` c98456f4…de14; controller `CONTROLLER-READOUT-CHECK.md` 0c629456…80d5 *(reported)* |
| p₃ = 67108819 | 1.1 | 2 | `87db15558f88429a9461f96f98b6972a89a92af0da9ca618d9730a442427e610` (`s3-run-p345/s3_result_67108819.json`) | `READOUT-67108819.json` 833c7fbf…9db: c ≡ 26869742 (= 9/512 mod p₃), only the all-plus row passes, 32 of 32. G1 agrees; the controller's rerun agrees | 6720/6720 units, 0 worker errors, 177.7 CPU-h; `SHA256SUMS-67108819` 6/6 OK; `CONTROLLER-READOUT-CHECK-p3.md` *(checked, controller)* |
| p₄ = 67108777 | 1.1 | 2 | `ea30962e1a1aecd73d0223f7c9fa384ca8cdcc25094e3f59942e6033eea6db7d` (`s3-run-p345/p4/s3_result_67108777.json`) | `READOUT-67108777.json` 5c433d23…36cd: c ≡ 20840421 (= 9/512 mod p₄), only the all-plus row passes, 32 of 32. G1 agrees; the controller reproduced it with a rebuilt detector (§6, step 4b) | 6720/6720 units, 0 worker errors, 176.9 CPU-h; `p4/SHA256SUMS-67108777` 6/6 OK; `CONTROLLER-READOUT-CHECK-p4.md` *(checked, controller)* |

The residues of 9/512 at p₃ and p₄ were computed by G1. They are a comparison, not an input. The proof does not use the per-prime agreement with 9/512; it uses only the residue vectors.

---

## 3. What must be trusted

**(T1) The frozen modular code computes the sums it claims.** The theorem concerns the rational numbers X_{s,o} defined by the package's specification. The only evidence that the 4 × 967,680 placement sums at each prime are reductions of those rationals is the package itself. There is one implementation of the full sum. The following support it; each tests a part:

1. **Blind integral formula.** For one labelled graph of each of the five shapes, B and the π0 agent computed the integral, Jacobian, both signs and the weight independently. They agree exactly modulo 67108859. The shared conventions limit this test (TWISTED-STATUS §2.2; `twisted/shared/theta-tests/COMPARISON.md`). *checked (controller; auditor)*
2. **Kernel against direct evaluation:** 160/160 numerators. **Driver against an independent symbolic program:** 160 + 60 configurations (`VALIDATION.txt`). **Presentation independence:** 22/22. *checked (B; rerun in each production self-test, e.g. `s3-run-p2/results/SELFTEST.txt`)*
3. **Goldens.** 5 placements on all 262 rows per prime (`golden_p.json`). They test the build and runtime on the production machine against a reference made by the same code on a trusted machine. They do not test the formulas. *checked (self-test part 2)*
4. **Consistency across primes.** 2820 values at eight primes, among them the four of the proof. Fractions reconstructed from seven primes have the right residue at the eighth: 2820 of 2820, largest height 56 bits of at most 90. This shows the code computes reductions of fixed rationals. *checked (self-test part 6, `s3-run-p2/results/SELFTEST.txt`)*
5. **Structural identities.** The skeleton identity (14/14 by B; 12/12 by the auditor, every control failing) and the Ward identity. The Ward identity is local, so it tests only within a shape. *checked*
6. **Proofs about the specification.** char0's denominator and height analysis (L1) and the exchange law (L7) are proofs about the frozen formulas. The observed vanishing of the even sums at p₁ is a check of the code against the exchange law. A coding error that broke charge-exchange symmetry would very likely have shown there. *proved / checked*

*Not covered:* an error common to all placements that preserves the identities in items 4–6, for example a wrong measure in one integration variable. B notes that the skeleton test does not detect such an error (TWISTED-STATUS §2.2). A referee who does not accept the package's arithmetic must re-run it, or write a second implementation of the placement sum.

**(T2) Provenance of the collections.** Each collection is a `collect` of 6720 unit files written by workers under `RUN-INFO.json` (prime, orientations, version). Workers refuse to mix runs. Integrity is supported by the run's `SHA256SUMS`, unit coverage, selected units recomputed on another machine (p₁: seven units plus three fresh nonempty and two empty, B6), the run's self-test and goldens, and the frozen readout. The operator must verify the collection manifests and unit coverage before the final step (REPORT-four-primes §3). *reported* (controller and runners); At p₃ and p₄ the controller checked SHA256SUMS (6/6 each), unit coverage (6720/6720) and RUN-INFO (§6, step 3).

**(T3) Static inputs.** These are released_tests.npy, fixture-detector.json, morning-affine-tests.json.gz and d9-mixed-result.json, with the hashes of §1.1. All are fixed before S3. Both consumers check the hashes.

**(T4) The final step.** There are two implementations of CRT plus exact projection; G1's was written blind to char0's code. Their agreement on the 262 recovered integers and on c is the check. The CPU cost is seconds.

**What a skeptical referee re-runs, and how long it takes** (rough forecasts):

| Item | What | Cost |
|---|---|---|
| (a) | seals, certificate replay (L1) and both final-step implementations (L4, L5) | minutes on one core *(forecast; consume.py: about 20 s, checked)* |
| (b) | audit-parent's independent bound and classical replay | not recorded (open item; not needed for the proof) |
| (c) | the package self-test at each prime | about 7–10 min per prime; the parts measured in `s3-run-p2/results/SELFTEST.txt` take 2 s to 223 s *(checked: read; total forecast)* |
| (d) | recomputation of a random sample of work units at a chosen prime against the collected unit files | 0.53–0.72 s per placement for both orientations on all 262 rows (package README benchmark). A unit has 144 placements, so about 1.5–2 min per unit *(reported; arithmetic checked)* |
| (e) | a full fresh collection at one prime, orientation 2 (967,680 placements) | From the controller's go for p₂ (25 Nov, 13:51Z) to completion (27 Nov, 00:30Z) was about 35 wall hours with 5 workers on the notebook. The actual start of the workers was not checked *(reported)*. That is roughly 150–200 CPU-hours *(forecast)*; four primes take four times that. This is the only way to remove (T2) without trusting the runs |

---

## 4. Scope

This is a theorem about the package's finite fixture. It concerns the twisted model's two-loop sums on 262 evaluations, the released detector and the released classical column. It says nothing beyond those 262 tests. In particular it is not a statement of cancellation of the classical obstruction in M-theory.

The physical reading remains conditional on the following:

- Chester–Pufu–Yin's α, an external input that is never evidence;
- the premises π0–π3 (the interacting twist, identification of the reduced model, admissibility of D(J), transport of the class);
- Hypothesis 7 and the marked lower link term N·r(K₂,link);
- the identification of the physical measure, including its orientation and phase.

For the physical side see `work/twisted/shared/TWISTED-STATUS-ADDENDUM-04.md` (d02829aa9644bd886bb052f19ea21fa92246ee9227dfe0de09b7394d6e2b7bf5) and the comparisons cited there. For the sign of the cancellation target see also `work/classical-sign/outbox/REPORT-classical-sign.md` (4a495fd15b63dd94b9ccdb28f014de99d4c70dcc0861f73f633d574603671517), item N14. This draft does not restate them.

---

## 5. Verification recipe

Run from `I8-workspace/work/`, on one core: `one() { nice -n 19 taskset -c 0 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 "$@"; }`. R1, R2, R3 and R4 are the four `s3_result.json` paths. Fp is each prime's frozen readout: p₁ text `s3-run/results/readout.txt`, otherwise the `READOUT-p.json`.

1. **Seals.** Each command prints "…: OK".
   ```
   (cd char0/outbox && one sha256sum -c COMMIT-four-primes.txt COMMIT-char0-classical.txt COMMIT-char0.txt)
   (cd audit-parent && one sha256sum -c COMMIT-VERIFY-four-primes.txt COMMIT-VERIFY-char0-classical.txt COMMIT-VERIFY-char0.txt)
   (cd orientation/outbox && one sha256sum -c COMMIT-exchange.txt)
   (cd crt-consumer-G1/outbox && one sha256sum -c COMMIT-crt-consumer.txt COMMIT-crt-consumer-followup1.txt COMMIT-crt-consumer-p2.txt)
   one sha256sum -c twisted/shared/TWISTED-STATUS-ADDENDUM-04.sha256
   ```
2. **Certificate L1.** No output and exit 0 (REPORT-four-primes §3).
   ```
   (cd char0 && one sha256sum -c outbox/FOUR-PRIME-VERIFY.sha256 && one python3 -B four_prime_bound.py | one cmp - outbox/FOUR-PRIME-BOUND.json)
   ```
3. **Collections.** `sha256sum R1 R2 R3 R4` must give the hashes in the L3 table. Then check each run's `SHA256SUMS`, unit coverage (6720/6720) and `RUN-INFO.json`.
4. **Frozen readouts.** For p₂, p₃ and p₄, run `cd strategy/agent-B/stages/package-v1.1 && one python3 -I -B readout.py Ri --json OUT-i.json`. Expected: "exactly one hypothesis passes" and the c residue in the L3 table. p₁ is read by v1.0/v1.1 (`readout.txt`).
5. **Recovery and projection, implementation 1 (G1).**
   ```
   (cd crt-consumer-G1 && one python3 -I -B consume.py --dx 2417884094545920000 --bound 4783217051294004635153056990494 \
       --frozen 67108859=F1 --frozen 67108837=F2 --frozen 67108819=F3 --frozen 67108777=F4 --json SUMMARY-p1-p4.json R1 R2 R3 R4)
   ```
   Expected, if the theorem holds: the per-prime lines "conditions failing: 0 of 31 … AGREES"; "lift: product of 4 distinct primes = 104 bits > 2*bound = 103 bits"; "exact projection over Q: c = 9/512 … conditions failing: 0 of 31 … distinct values … over the 32 rows: 1"; and finally **`VERDICT: lifted; c = 9/512; all 31 conditions hold over Q`**, exit 0.
6. **Recovery, implementation 2 (char0).**
   ```
   (cd char0 && one python3 -B four_prime_bound.py --recover R1 R2 R3 R4 > RECOVERED-p1-p4.json)
   ```
   This prints the bound receipt with the centred numerators d·X₂ ("numerators"). The rationals are then projected with `check_projection.py`'s fixed detector, by the formula of REPORT-char0 §3–4.
7. **Agreement of the two recoveries.** Expected: True.
   ```
   one python3 -I -c "import json;a=[int(x) for x in json.load(open('crt-consumer-G1/SUMMARY-p1-p4.json'))['Y']];b=[int(x) for x in json.load(open('char0/RECOVERED-p1-p4.json'))['numerators']];print(a==b)"
   ```
8. **Self-tests of the consumer.**
   ```
   (cd crt-consumer-G1 && one python3 -I -B consume.py --selftest && one python3 -I -B followup1_tests.py)
   ```
   Expected: "39 of 39" and "20 of 20".

The run is recorded in §6.

---

*Notes for completion.*

1. Fill the P3 and P4 placeholders from the runs, fill the RUN placeholder from steps 5–7, and record who verified L7 independently. *(Done on 30 Nov 2026; §6.)*
2. Seal the completed version separately; this draft stays sealed as written.
3. The output paths in steps 6–7 are suggestions. char0's `--recover` writes to stdout.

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
