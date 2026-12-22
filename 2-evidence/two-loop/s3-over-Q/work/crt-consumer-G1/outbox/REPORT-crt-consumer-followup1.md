# REPORT — CRT consumer (G1): FOLLOWUP-001, a second (denominator, bound) pair

G1 (Opus) wrote this on 26 November 2026, around 19:30Z. It answers `crt-consumer-G1/inbox/FOLLOWUP-001.md` (controller, 19:20Z). The main report `REPORT-crt-consumer.md` (sealed, sha256 0e638ff5…21f1) was sealed before this FOLLOWUP was read, so this supplement is sealed separately.

**Labels.** *proved* / *checked* / *reported* / *forecast* / *heuristic* / *conditional* / *open*.

## 1. The program

`consume.py` is **unchanged**: sha256 `e436cbfe8a56acc553a50e00f1db913149107739f6d29dd1357bc01b5f99d762`, the hash sealed in the main report. It already takes the denominator (`--dx`, `dx=`) and the bound (`--bound`, `bound=`) as parameters. It was not edited, because its hash is sealed.

The new tests are in a separate driver, `followup1_tests.py` (sha256 `9f0aadddc9fd17a7c825b9d761a2022b0ff81e0cac3e470f3f632a50db38fea6`). The driver imports `consume.py` unchanged. It also contains a second, plain CRT for the comparison of lifts. For the SHARP pair (§2), run:

    python3 -I -B consume.py --dx 2417884094545920000 --bound 4783217051294004635153056990494 [--frozen P=FILE ...] RESULT.json ...

## 2. The two pairs

| Tag | Denominator | Bound on \|denominator·(X₂)_r\| | Source | Label |
|---|---|---|---|---|
| OLD | D_X = 15559084148402995200000 | 53249157199923447662626928276275200000 | REPORT-char0 §§1–2 | reported |
| SHARP | d = 2417884094545920000 | B = 4783217051294004635153056990494 | FOLLOWUP-001: char0's sharper sealed certificate, being verified by audit-parent | reported (unverified by G1) |

Both pairs use the same raw sum X₂, before the division by four. D_X/d = 6435 *(checked)*.

The four primes 67108859, 67108837, 67108819, 67108777 give the following *(checked)*:

- all four are prime;
- M₄ = 20282360037730328997864673906829 (104 bits), the value FOLLOWUP-001 states;
- 2B = 9566434102588009270306113980988 (103 bits), so **2B < M₄**: four primes suffice for SHARP;
- 2·bound(OLD) has 127 bits, so four primes do not suffice for OLD.

## 3. Tests — 20 of 20 as required

Transcript: `outbox/TRANSCRIPT-followup1.txt` (seed 20261127, 12 s, one core, nice 19). Each test is listed with the pair it used. "Fifth prime" means 61990079, drawn at random in (6·10⁷, 2²⁶).

| Pair | Test | Result |
|---|---|---|
| OLD | planted c = 9/512 and c = −1/3, at the four primes | "modulus insufficient" (104 ≤ 127 bits), as required |
| OLD | the same at the four primes plus the fifth | lifted; exact c recovered; 31 conditions hold; all 262 integers recovered |
| OLD | three primes | modulus insufficient |
| OLD | five primes, entries ±bound (just inside) | the plain CRT recovers them exactly. consume.py passes the lift and then refuses the random vector at the exact projection over Q (gate off) |
| OLD | five primes, one entry +(bound+1) and one entry −(bound+1) (just outside) | refused: "centred lift … exceeds the declared bound" |
| SHARP | planted c = 9/512 and c = −1/3, at the four primes and at four plus the fifth | lifted; exact c; 31 conditions; integers recovered |
| SHARP | three primes | modulus insufficient |
| SHARP | four primes, entries ±B (just inside) | the plain CRT recovers them exactly; consume.py passes the lift, then fails proportionality over Q (gate off) |
| SHARP | four primes, one entry ±(B+1) (just outside) | refused: "exceeds the declared bound" |
| cross | data built with D_X, read with SHARP at four primes | lifted, c = 9/512 (d·X₂ = Y/6435 lies within B) |
| — | M₄ equals the value stated in FOLLOWUP-001 | yes |

## 4. Scope

- **Checked:** the consumer handles both pairs correctly, switches at the stated moduli, and refuses values outside each pair's bound.
- **Reported, not checked by G1:** whether d clears X₂ and whether B bounds d·X₂ — that is, whether the SHARP certificate is correct. If B were too small for the true X₂, a genuine collection would be refused loudly ("exceeds the declared bound"); it would not be misread.
- **Blindness unchanged:** char0's code, `work/char0/classical-work/` and `work/audit-parent/` were not opened. The SHARP numbers were taken from FOLLOWUP-001 only.
