# Completed preparation for primes 3–5

**Checked.** All three private calibrations are ready for the controller. Each detector's rational physical column equals the release on all 262 rows. For each prime, all 2,820 golden scalars were predicted with that prime held out, and a direct orientation-2 call matched every stored row at one placement from each of the five shapes. The full package self-test passed separately at each prime. All work was sequential. Production work units and worker pools started in this preparation both number zero.

| Prime | Exact release rows | Synthetic trials | Golden placements | Held-out scalars | Orientation-2 rows on five placements |
|---:|---:|---:|---:|---:|---:|
| 67108819 | 262/262 | 20/20 | 5/5 | 2,820/2,820 | 1,310/1,310 |
| 67108777 | 262/262 | 20/20 | 5/5 | 2,820/2,820 | 1,310/1,310 |
| 67108763 | 262/262 | 20/20 | 5/5 | 2,820/2,820 | 1,310/1,310 |

## Evidence and controls

**Checked.** The private archive supplied under FOLLOWUP-004 is `inputs/certificates.zip` in staging. Its SHA-256 is `a66f69e48ab9fe05546e7998cf32c22e3d3c9725e9c08e6c3a89f4802d6c6edf`. The independent mixed release has SHA-256 `43c5cbcab5ae4b21580423c0cd0d0bc91894f0fb7bdf0cf9df32f9262cf14cfc`. The copied v1.1 manifest has SHA-256 `26e975c8e5e2466269cc3ee8fb317ecae0f9538b95bd38d7619c5c07e2dce5c8`. All 18 frozen members and the original 20-file staging inventory verified before preparation and again after the checks.

**Checked.** For each prime, frozen `make_detector.py` independently solved the rational system from the archive, verified rank 230, verified annihilation by the released row, checked invertibility of denominators, and reported exact equality on all 262 entries. The preparation required that equality line to pass. A separate exact-fraction reduction of the mixed JSON column matched all 262 entries of the newly built detector at each prime. The modular readout checked rank 230, the 32-dimensional left kernel, its annihilation of the matrix, nonzero action on the physical column and annihilation by the released row. At each prime all 20 synthetic trials passed and the random controls had zero false positives.

**Checked.** At 67108819 the staged production detector is the original shipped file. The independent rebuild is `preflight/rebuilt-detector_67108819.npz`. All entries of `M`, `P`, `released_row` and `prime` agreed. 4 of the four uncompressed NPY members also match byte for byte. The rebuild's archive SHA-256 is `020d9593930f06fe8573651dd2f83d08d2940aa2c5977a16b509ff8333509982`. Both files are recorded in the manifest.

**Checked.** Each golden contains the same five shape/placement records as the frozen first-prime anchor. Each record has 524 S3 entries (262 rows in each orientation) and 40 Ward entries (ten directions on four configurations). At each target, the frozen self-test matched 160 direct numerator checks, all five goldens, 22 alternate orbit presentations, three skeletons linking five shapes, the eight-prime consistency test, and all eight synthetic reconstruction-chain trials. Its frozen-anchor and corrupted-input controls passed.

**Checked.** In the additional validation, the prime order was permuted in memory so that each target in turn was withheld. Seven other primes supplied the rational predictions. The predictions matched the target on 2,820/2,820 scalars each time, the frozen anchor reproduced and the changed-residue control was rejected. Predictor primes and test counts are recorded separately in `preflight/heldout_<prime>.json`. The default package files retain their frozen hashes.

**Checked.** For each target, the single-placement evaluator was also called directly with `ORIENT=(2,)` on one golden placement per shape, 166, 256, 346, 355 and 445. The computed orientation-2 entries matched the golden on all 262 rows of every shape, with nonzero entries in every tested shape. The omitted orientation's storage was zero throughout. These direct fixed-placement checks did not create S3 work units.

## Calibration artifacts

**Checked.** The following SHA-256 digests apply to the operator-facing files under `work/s3-run-p345/staging/package-v1.1/`. Each pair also has a `preflight/calibration_<prime>.sha256` manifest.

| Prime | Detector SHA-256 | Golden SHA-256 |
|---:|---|---|
| 67108819 | `9cb86d9e5ace99899274820de4759fc702223573582a27ed52b2ee4e80275ff1` | `eda45106ca50bd13eb073fb26f83228fc194d756adfa4d09bedcef21b5e5bc1a` |
| 67108777 | `045c17f67679ae88b9b6533cd7e6bc3665f0cf7187cc9b894335c77427c0e120` | `89df479c1e03d0a0c2f8983a5293ffc7a47cca97fc85c3bfc07af438ebc06917` |
| 67108763 | `a062933aac157202847c9a9ddef2fa35af53efbf3bd5cab465355dda5a43bf97` | `a2f01f90895a4b2b90f32f971c5f1a7574b57899321b21419a7c840f1a0035b1` |

## Measured preparation cost

**Checked.** Linux/WSL stages ran with single-CPU affinity and niceness 19. The frozen detector builder used the existing Windows Python with FLINT 0.9.0 and NumPy 2.3.5, launched sequentially from the same nice-19 WSL process. The numerical process verified a one-CPU affinity mask, Windows IDLE priority and one FLINT thread. BLAS and OpenMP thread limits were one. The FLINT builder and Linux validation did not overlap.

| Prime | Detector build CPU s | Synthetic CPU s | Golden generation CPU s | Package self-test CPU s | Held-out and single-placement CPU s |
|---:|---:|---:|---:|---:|---:|
| 67108819 | 90.39 | 3.66 | 24.19 | 395.53 | 122.85 |
| 67108777 | 84.12 | 4.98 | 24.98 | 494.93 | 133.65 |
| 67108763 | 89.70 | 3.13 | 15.81 | 400.97 | 128.51 |

**Checked.** The timed numerical stages total 2,017.41 CPU-seconds (33.62 CPU-minutes). The sealed preparation forecast was 15–30 CPU-minutes for all three primes. Setup, file hashing and additional receipt-level validation are outside that subtotal. The final column includes the direct orientation-2 reads and the eight-prime replay used to validate the held-out target.

## Full staging inventory and seal

**Checked.** `work/char0/outbox/PREP-staging-2.sha256` records all 62 staged files, including the supplied archive, frozen package, generated goldens and detectors, compiled kernels, comparison receipts and logs. Its SHA-256 is `752afc1d897119c04be2a067f797d9e9d805c0689c903dd87597e8ea99131b0f`. Every entry was rehashed and matched. The earlier `PREP-primes.md` remains authenticated by SHA-256 `8b9df090aed691022cd2cfac24c56720232a5b56fd7484e126ba5959b837c9c7`. The earlier report records the missing prerequisite at the time of its seal.

**Checked.** Verify the inventory from `work/s3-run-p345/staging/` with `nice -n 19 taskset -c 0 sha256sum -c ../../char0/outbox/PREP-staging-2.sha256`. From `work/char0/outbox/` verify this report with `nice -n 19 taskset -c 0 sha256sum -c COMMIT-PREP-primes-2.txt`. The exact staging inventory is reproduced below.

```text
a66f69e48ab9fe05546e7998cf32c22e3d3c9725e9c08e6c3a89f4802d6c6edf  inputs/certificates.zip
0f724e96f7b8d37304fca16df9908daafcbe2ee329b4604397c452242d289740  package-v1.1/PRIME.txt
7e7f7193df0d5336265522045c3cf123c29a04e83334c97a257e0bfba715db07  package-v1.1/README.md
e3671142ad0defd204cdd5434dcc383f55bd6c655a8c26444cfbf5eeebdda732  package-v1.1/RUN-ON-HPC.md
02bc7124af6fca73d1e70062945dfa4669cc0f9ba9f2ee149a8ab851ec700da8  package-v1.1/RUN-ON-NOTEBOOK.md
26e975c8e5e2466269cc3ee8fb317ecae0f9538b95bd38d7619c5c07e2dce5c8  package-v1.1/SHA256SUMS
8db06a030a3742b989846762aa5088e750163f0fdf994c72aaf64f39cf8c0b04  package-v1.1/VALIDATION.txt
a062933aac157202847c9a9ddef2fa35af53efbf3bd5cab465355dda5a43bf97  package-v1.1/detector_67108763.npz
045c17f67679ae88b9b6533cd7e6bc3665f0cf7187cc9b894335c77427c0e120  package-v1.1/detector_67108777.npz
9cb86d9e5ace99899274820de4759fc702223573582a27ed52b2ee4e80275ff1  package-v1.1/detector_67108819.npz
cc55b62e687f342df1894e65bcf7e2a7da8e70db5385cba56de17ce7b1866df1  package-v1.1/detector_67108837.npz
bb9619989034a12a949c62d31ac4bcf55cb251bbfb447c17a68b084f8622acd8  package-v1.1/detector_67108859.npz
a2f01f90895a4b2b90f32f971c5f1a7574b57899321b21419a7c840f1a0035b1  package-v1.1/golden_67108763.json
89df479c1e03d0a0c2f8983a5293ffc7a47cca97fc85c3bfc07af438ebc06917  package-v1.1/golden_67108777.json
eda45106ca50bd13eb073fb26f83228fc194d756adfa4d09bedcef21b5e5bc1a  package-v1.1/golden_67108819.json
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
5191cada18d5414986332040de5c9fde81d6861aeb6ea8cc3266f5e85804fcc3  package-v1.1/theta_kernel_67108747.so
48c4c86482a84401f6a350b897f9efda67a9126baab202dfd0671b4acdda9ecf  package-v1.1/theta_kernel_67108753.so
a221ae5fed6727868b26ab3fbac24a7d468c8b9ba18c57ac2515c54384215a65  package-v1.1/theta_kernel_67108757.so
6d9d818e051652b3cf3c6f1ad849f97a33ec4b39dd4068493ec5c813e44353cf  package-v1.1/theta_kernel_67108763.so
ae92f2270ca3a2f97ce5eb0a53b8a5ded913887935c7c9a1141c3e01bcd1885c  package-v1.1/theta_kernel_67108763_big.so
8e61d3843e5698c92315569a0e0d5460fff4c7406a7d3d426aa14ae997b6dde8  package-v1.1/theta_kernel_67108777.so
f4a848923c5b541b768f0f391ef2523f2cd5d2a36bde2240b0ab9409fef1043c  package-v1.1/theta_kernel_67108777_big.so
9a806b06fc4d86144391d4a6b832ea99804b0e6d5d441b47dc5cc71aa4ac2490  package-v1.1/theta_kernel_67108819.so
8bece1f94333a8b77b8e2dd9ca5ea54c3e1335f54040888f9dc0cac52f75180e  package-v1.1/theta_kernel_67108819_big.so
a868705f92b2b08198f867bff61cc391f1a47262f2fca67ec5c3d8b90ad94941  package-v1.1/theta_kernel_67108837.so
99f3600ddcbddb62c5b913e8de4423247106b06ba5fa0eff2623c07e834feb59  package-v1.1/theta_kernel_67108859.so
116e8da832b41842290905f3ac71b3a8038fe6a14b51135bd733c9d8d989c1cd  preflight/calibration_67108763.sha256
0ac90122fe80e32078ad3724447c4e73121e12269c210164da2ce7fd9d8aba91  preflight/calibration_67108777.sha256
2a7dc31225db343f74911d7a2c8253dcdc167972886c812c41de7d36553967e1  preflight/calibration_67108819.sha256
434248fc44a0d27d7d54d73d98558bbf7ff1474a4e270e4322a9c91e95332e2c  preflight/detector-check_67108763.json
1250ab4302bf34ab0aa20d5aed4923575a3cf824c2a316418fffbbf4f4445e86  preflight/detector-check_67108777.json
e53f3352e75963e1db72c64e756051bff9de66a0851d98baa639f6a85b392de8  preflight/detector-check_67108819.json
1ab2fd4307ded5377629919bcefe717b8b8d81b4b9b7f9256d15631fd7d66a12  preflight/detector_67108763.log
d4218420c8f8b5a84ca4621ae5a09331854ac8469df0d237b2222b8a6660795e  preflight/detector_67108777.log
84786732561a6d0fb3fbef4744b1d31351f7c412c9d7a0cf14c05782e13640e7  preflight/detector_67108819.log
bcfa6a55531315845a95670406321c0d6062710c1e65d16e94315ca884c18a9e  preflight/golden-selftest_67108763.json
0be16951cb741e83d7d098a27995132d6205c963fb4ba400b38891e42f79627b  preflight/golden-selftest_67108777.json
ea92dfcc0a521544aea149ab502e4a211ebcd358e86690fc840c8e84a707a26e  preflight/golden-selftest_67108819.json
91ea8bb98b2053e92af2c343612eb352414db1b9ad0fd5da965e9489c5cc4ddc  preflight/golden_67108763.log
efeb570760ffd9994d543e28fb4488950a4bfaebd6a6117d07ef5d506951a710  preflight/golden_67108777.log
7f0ee5bfefb2c06b497fdbbca4315384357d0197637c85cb5a407fe9a7ad15da  preflight/golden_67108819.log
6f1cc8715e450461e6a36f9b11eb8e47d49e7d6de929cce13b43af804cefa8c1  preflight/heldout_67108763.json
7e0a77cdab9b3fa786541cd7af189ddcf87dfc6e33a05716d28bca059a3e2fda  preflight/heldout_67108777.json
7b9f8fc7ae0e9a04720e5c1621894456ecb29b794b6aab729a607380e1a134b9  preflight/heldout_67108819.json
b8539eccae1704d96496fd7c7a323f17f9979d8674e1341cb1774cdb0405aa81  preflight/package-integrity.log
020d9593930f06fe8573651dd2f83d08d2940aa2c5977a16b509ff8333509982  preflight/rebuilt-detector_67108819.npz
12b6d444fa9b5c65e145ef515a1dbb3fbaa703dbade2d87ab599036a72da8343  preflight/selftest_67108763.log
862ef69350479998691bfea264e5f062d0aea07bbb572e2454840b44d77fa434  preflight/selftest_67108777.log
fd5623d871093093eeae2db09e5bb49e2c136b188fb7a6155209ef67f3d28ba1  preflight/selftest_67108819.log
be667049ab46ee07c41e9cd7425358f3b303d7d8a9d1ce54ea4a399ede8ca30c  preflight/synthetic_67108763.log
be667049ab46ee07c41e9cd7425358f3b303d7d8a9d1ce54ea4a399ede8ca30c  preflight/synthetic_67108777.log
be667049ab46ee07c41e9cd7425358f3b303d7d8a9d1ce54ea4a399ede8ca30c  preflight/synthetic_67108819.log
```
