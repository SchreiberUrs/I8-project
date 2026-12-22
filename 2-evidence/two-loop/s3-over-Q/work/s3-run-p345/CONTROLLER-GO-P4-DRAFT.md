# DRAFT — controller GO for the fourth and last prime (67108777), gated after the third (not yet valid)

Controller, 27 Nov 2026, 03:30Z. **This draft is not an instruction.** It becomes one only as a new file `CONTROLLER-GO-P4.md`, written by the controller after Urs approves.

**Why only one more prime.** Four primes suffice for the proof over Q (char0 REPORT-four-primes 4dbca223…, independently verified by audit-parent VERIFY-four-primes 600a5b49…). 67108763 is not needed.

**Cost:** about 30–35 wall-hours on 5 of 12 threads, about 170 worker-hours.

**Gate (the same as for the third prime):**
- the third-prime run (67108819) is complete: 6720/6720 units, 0 worker errors, collect succeeded, readout published in `work/s3-run-p345/`;
- its readout has the registered all-plus row passing 32 of 32 with **c ≡ 9/512 mod 67108819, that is **c = 26869742** (computed by the controller: 9·512⁻¹ mod 67108819). For the fourth prime the corresponding value is 20840421 mod 67108777;
- no `work/s3-run-p345/STOP` file;
- the third-prime launcher and workers have exited.

**Run:**
- prime 67108777, orientation 2, five workers, from the char0-sealed staging (detector and golden for 67108777, inventory PREP-staging-2.sha256);
- self-test first;
- a fresh output directory;
- collect, then readout with `--json READOUT-67108777.json`;
- publish everything to `work/s3-run-p345/` and keep the raw per-shape arrays.

STOP works as before. After this prime, stop.

**Afterwards (controller):** four-prime recovery with char0's `four_prime_bound.py --recover` and G1's independent `consume.py --dx 2417884094545920000 --bound 4783217051294004635153056990494`, on the four collections. Then apply the detector exactly over Q. This proves (or refutes) N·A₂ = c·N·P with c = 9/512 over Q on all 31 conditions.
