#!/usr/bin/env python3
"""Controller: build PROOF-S3.md from the sealed PROOF-S3-DRAFT.md (f5829f79...) by exact, asserted
substitutions, and append section 6 (completion record). Run from work/proof-over-Q."""
import hashlib, sys
src = open('PROOF-S3-DRAFT.md', encoding='utf-8').read()
assert hashlib.sha256(src.encode('utf-8')).hexdigest() == 'f5829f7965a9c84eef6aedc5b534ac688c16333f185f4829adba9c26e2aa8c01'
R = [
 ('# PROOF-S3 (draft): the S3 class equation over Q on the released fixture',
  '# PROOF-S3: the S3 class equation over Q on the released fixture'),
 ('**Status: draft. Final numbers pending.** Prepared under human direction for the controller, in answer to `crt-consumer-G1/inbox/FOLLOWUP-002.md`, 27 November 2026, about 06:40Z. Workspace only; nothing here is public.',
  '**Status: final (workspace).** Completed by the controller on 30 November 2026, about 02:00Z. It is built from the draft `PROOF-S3-DRAFT.md` (f5829f79…), which stays sealed as written. The draft was prepared under human direction for the controller, in answer to `crt-consumer-G1/inbox/FOLLOWUP-002.md`, on 27 November 2026, about 06:40Z. Workspace only; nothing here is public.'),
 ('Placeholders are written ⟨P3: …⟩, ⟨P4: …⟩ and ⟨RUN: …⟩. They are filled when the collections at 67108819 and 67108777 exist and the final step has been run.',
  'The draft\'s placeholders (P3, P4 and RUN) are filled below. The run and its transcripts are recorded in §6.'),
 ('| L3 | modular collections at p₁, p₂, p₃, p₄ | p₁ and p₂ checked; **⟨P3⟩ ⟨P4⟩ open** (p₃ running; p₄ approved, gated after p₃) |',
  '| L3 | modular collections at p₁, p₂, p₃, p₄ | checked at all four primes (p₃: 28 Nov; p₄: 30 Nov; §6) |'),
 ('| L4 | CRT recovery of X₂ in two independent implementations | both implementations exist and are tested on synthetic data; **⟨RUN⟩ open** |',
  '| L4 | CRT recovery of X₂ in two independent implementations | **proved (given L1–L3)**; run on 30 Nov: both implementations give the identical 262 integers (§6) |'),
 ('| L5 | exact projection by the rational detector: c and the 31 conditions | implemented twice; **⟨RUN⟩ open** |',
  '| L5 | exact projection by the rational detector: c and the 31 conditions | **checked** (exact rational computation, 30 Nov): c = 9/512, 0 of 31 conditions failing, c reduces to the modular c at all four primes (§6) |'),
 ('| L7 | exchange law X₁ = −X₂ (two-orientation form) | proved (orientation agent); independent verification ⟨to be recorded⟩ |',
  '| L7 | exchange law X₁ = −X₂ (two-orientation form) | proved (orientation agent); verified independently (audit-parent, `VERIFY-exchange.md` 0b0437c6…; §6) |'),
 ('**Theorem (S3 over Q, registered read; open until ⟨RUN⟩).** Over Q,',
  '**Theorem (S3 over Q, registered read; proved, given the trust base T1–T3 of §3).** Over Q,'),
 ('**Form of the final numbers.** ⟨RUN: c = …; conditions failing: …; recovered rows identical in both implementations: yes/no⟩.',
  '**Final numbers (30 Nov 2026, §6).** c = 9/512; conditions failing: 0 of 31; recovered rows identical in both implementations: yes (262 of 262).'),
 ('| proved (given L1–L3); ⟨RUN⟩ |',
  '| proved (given L1–L3); run on 30 Nov: identical 262 integers (§6) |'),
 ('| ⟨RUN⟩. The implementations are tested:',
  '| checked on 30 Nov: VERDICT "lifted; c = 9/512; all 31 conditions hold over Q" (§6). The implementations are tested:'),
 ('| proved (orientation agent); ⟨independent verification: to be recorded⟩.',
  '| proved (orientation agent); verified independently by audit-parent, `work/audit-parent/outbox/VERIFY-exchange.md` 0b0437c6b7a7075d7f9b8aedc458e4bae2980bb139db8652bfa737036674e315 (verdict: proved).'),
 ('| p₃ = 67108819 | 1.1 | 2 | ⟨P3: hash⟩ (`s3-run-p345/…`) | ⟨P3: c residue; 9/512 ≡ 26869742⟩ | ⟨P3⟩. At 06:20Z, 1270/6720 units, 25.2 h remaining *(reported: `s3-run-p345/STATE.json`)* |',
  '| p₃ = 67108819 | 1.1 | 2 | `87db15558f88429a9461f96f98b6972a89a92af0da9ca618d9730a442427e610` (`s3-run-p345/s3_result_67108819.json`) | `READOUT-67108819.json` 833c7fbf…9db: c ≡ 26869742 (= 9/512 mod p₃), only the all-plus row passes, 32 of 32. G1 agrees; the controller\'s rerun agrees | 6720/6720 units, 0 worker errors, 177.7 CPU-h; `SHA256SUMS-67108819` 6/6 OK; `CONTROLLER-READOUT-CHECK-p3.md` *(checked, controller)* |'),
 ('| p₄ = 67108777 | 1.1 | 2 | ⟨P4: hash⟩ | ⟨P4: c residue; 9/512 ≡ 20840421⟩ | ⟨P4⟩. Approved and gated after p₃ (`CONTROLLER-GO-P4.md`) *(reported)* |',
  '| p₄ = 67108777 | 1.1 | 2 | `ea30962e1a1aecd73d0223f7c9fa384ca8cdcc25094e3f59942e6033eea6db7d` (`s3-run-p345/p4/s3_result_67108777.json`) | `READOUT-67108777.json` 5c433d23…36cd: c ≡ 20840421 (= 9/512 mod p₄), only the all-plus row passes, 32 of 32. G1 agrees; the controller reproduced it with a rebuilt detector (§6, step 4b) | 6720/6720 units, 0 worker errors, 176.9 CPU-h; `p4/SHA256SUMS-67108777` 6/6 OK; `CONTROLLER-READOUT-CHECK-p4.md` *(checked, controller)* |'),
 ('per prime ⟨P3⟩ ⟨P4⟩.',
  'At p₃ and p₄ the controller checked SHA256SUMS (6/6 each), unit coverage (6720/6720) and RUN-INFO (§6, step 3).'),
 ('| ⟨to be recorded from audit-parent\'s notes⟩ |',
  '| not recorded (open item; not needed for the proof) |'),
 ('⟨RUN: transcripts and their hashes, the date, and who ran each step.⟩',
  'The run is recorded in §6.'),
 ('1. Fill ⟨P3⟩ and ⟨P4⟩ from the runs, fill ⟨RUN⟩ from steps 5–7, and record who verified L7 independently.',
  '1. Fill the P3 and P4 placeholders from the runs, fill the RUN placeholder from steps 5–7, and record who verified L7 independently. *(Done on 30 Nov 2026; §6.)*'),
]
out = src
for old, new in R:
    n = out.count(old)
    assert n == 1, (n, old[:80])
    out = out.replace(old, new)
assert '⟨P3' not in out and '⟨P4' not in out and '⟨RUN' not in out, 'placeholder left'
out = out.rstrip('\n') + '\n\n' + open(sys.argv[1], encoding='utf-8').read()
open('PROOF-S3.md', 'w', encoding='utf-8').write(out)
print('written PROOF-S3.md', hashlib.sha256(out.encode('utf-8')).hexdigest())
