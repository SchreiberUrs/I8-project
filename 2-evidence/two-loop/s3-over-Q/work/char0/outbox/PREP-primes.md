# Preparation of primes 3–5

**Open — blocked at detector generation.** The frozen package is staged and verified. The remaining prerequisite is a private copy of the release archive `certificates.zip` with SHA-256 **`a66f69e48ab9fe05546e7998cf32c22e3d3c9725e9c08e6c3a89f4802d6c6edf`**. The detector builder requires its exact rational source matrices. Preparation stopped at the missing-input instruction in FOLLOWUP-003. A suitable handoff location is `work/s3-run-p345/staging/inputs/certificates.zip` in the private workspace.

**Checked.** All 18 members of frozen v1.1 in `work/s3-run-p345/staging/package-v1.1/` pass the original SHA-256 manifest. The manifest itself has SHA-256 `26e975c8e5e2466269cc3ee8fb317ecae0f9538b95bd38d7619c5c07e2dce5c8`. The separate private `work/audit-twisted/replay/d9/d9-mixed-result.json` matches `43c5cbcab5ae4b21580423c0cd0d0bc91894f0fb7bdf0cf9df32f9262cf14cfc`. The sealed run plan verified before staging. These checks establish integrity of the staged inputs. The independent equality against all 262 entries of the physical column still requires rebuilding the detector.

**Checked.** Filename discovery found no `certificates.zip` in the private project tree, `Documents/Codex` or `Downloads`. The private paper-3 audit brief and the private papers backup have no member of that name. The public `I8` folder was excluded. The default WSL Python imports NumPy and GCC is available. An existing private Windows interpreter at `work/audit-C-contour/.venv/Scripts/python.exe` imports python-flint 0.9.0 and NumPy 2.3.5 and returned the correct rank on a rational matrix. The default WSL interpreter has no importable `flint`. The Windows probe used a single CPU and idle priority under the single-core nice-19 WSL invocation. A detector build with that interpreter would require Windows-format paths.

| Prime | Detector state | Golden and validation state |
|---:|---|---|
| 67108819 | **Checked.** Shipped file copied and hash-verified. **Open.** Exact rebuild and all-262-row comparison pending. | **Open.** Golden generation, per-prime self-test, synthetic readout and held-out placement checks pending. |
| 67108777 | **Open.** Generation and all-262-row comparison pending. | **Open.** Same checks pending. |
| 67108763 | **Open.** Generation and all-262-row comparison pending. | **Open.** Same checks pending. |

**Checked.** The staged calibration inventory consists of the three shipped detectors and the two shipped golden files for primes one and two. New golden files, production units and worker pools launched in this preparation each number zero. The single-core preparation stopped before any numerical placement run.

## File integrity

**Checked.** The 20 lines below cover every staged file, including the copied manifest and the integrity log. The same lines are in `work/char0/outbox/PREP-staging.sha256`, SHA-256 `7d9682692ec7bc3aa082d6cd15f4d9fb80e33d5271222817a3d4044521fae362`. From the staging root, verify them with `nice -n 19 taskset -c 0 sha256sum -c ../../char0/outbox/PREP-staging.sha256`. From `work/char0/outbox`, verify this report with `nice -n 19 taskset -c 0 sha256sum -c COMMIT-PREP-primes.txt`.

```text
0f724e96f7b8d37304fca16df9908daafcbe2ee329b4604397c452242d289740  package-v1.1/PRIME.txt
7e7f7193df0d5336265522045c3cf123c29a04e83334c97a257e0bfba715db07  package-v1.1/README.md
e3671142ad0defd204cdd5434dcc383f55bd6c655a8c26444cfbf5eeebdda732  package-v1.1/RUN-ON-HPC.md
02bc7124af6fca73d1e70062945dfa4669cc0f9ba9f2ee149a8ab851ec700da8  package-v1.1/RUN-ON-NOTEBOOK.md
26e975c8e5e2466269cc3ee8fb317ecae0f9538b95bd38d7619c5c07e2dce5c8  package-v1.1/SHA256SUMS
8db06a030a3742b989846762aa5088e750163f0fdf994c72aaf64f39cf8c0b04  package-v1.1/VALIDATION.txt
9cb86d9e5ace99899274820de4759fc702223573582a27ed52b2ee4e80275ff1  package-v1.1/detector_67108819.npz
cc55b62e687f342df1894e65bcf7e2a7da8e70db5385cba56de17ce7b1866df1  package-v1.1/detector_67108837.npz
bb9619989034a12a949c62d31ac4bcf55cb251bbfb447c17a68b084f8622acd8  package-v1.1/detector_67108859.npz
6acf39721ed938df7b4d148057d714aa826ee79f0624ab798482fccb4dc522ea  package-v1.1/golden_67108837.json
0a7d80fb2d7cc0e6d8cf3fe3e0f52b767d1f4f677c434ac290ed5b1a37bde73f  package-v1.1/golden_67108859.json
595e77ebff6f67ea12efcec28467517e138ce7ca6feb5826eeced2302fa85293  package-v1.1/i8theta.py
90016df7aa09845fe67679cf0ff84c62455feefc7135537ef693dadd14336f53  package-v1.1/make_detector.py
40e88a9e976b75ae97697b547f4a305a4c84db6364039a23b2c83a9acdf1f48a  package-v1.1/readout.py
e8a2edf8ea831dc41ce191c8bd4b86119dbb925ac004b6bd9c3d999c3bae3fd8  package-v1.1/reconstruct.py
b0ecf148608f60e0f46c544d3cccb39b337e54c355e6c7f11f1074f5b330eefc  package-v1.1/released_tests.npy
8a07ce60b940e4544e8d3589b7fd26bf17605f54d61f9852b21b30952c494b55  package-v1.1/run_all.py
d4a2fb4cff31c68cc9f3b14d8e754fa205f2869b7ef8b0cbb1db28968a445eed  package-v1.1/selftest.py
0d7785a126748c33f24c1af6b818177bbeaebb5e94cc2754bf86e39da4141e87  package-v1.1/theta_kernel.c
b8539eccae1704d96496fd7c7a323f17f9979d8674e1341cb1774cdb0405aa81  preflight/package-integrity.log
```
