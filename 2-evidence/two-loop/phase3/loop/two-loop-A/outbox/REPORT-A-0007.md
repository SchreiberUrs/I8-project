**Superseded by INSTR-A-0008. The single-Gram benchmark fell from 163.140625 to 0.375 CPU seconds (435.04-fold). An entire degree-eight polynomial, including its independent off-grid check, took 255.06 CPU seconds.** The first interval tensor implementation took 7.75 CPU seconds (21.05-fold). The optimized version contracts the same ordered-simplex moment tensor by homogeneous Horner evaluation. It independently reproduces every one of the 153 open path moments and the original 21-placement period,

-18246527775444296118133444165430400864675006201229088365789589249771424711604121728
/22412130937036419754079891199199578840373125.


The 35 conserving three-leg scalar circuits give 35 values, 105 independent first derivatives and 25 second derivatives at degree eight. Their 165-square integer minor is nonsingular over the rationals. At degree seven, 35 values and 85 first derivatives span all 120 coefficients. Across three labelled orders, individual degree-eight values took 0.31–1.00 CPU s, first derivatives 0.70–2.45 s and second derivatives 2.25–5.03 s. The successful full reconstruction fixes one graph, one Gram and the original Wick numerator. All 165 coefficients are nonzero. A direct period at a four-leg direction outside the stencil agrees exactly. The run used 500.85 elapsed seconds and 384.4 MB peak RSS. Against the old 165 × 163.14 extrapolation the measured polynomial-level gain is 105.5-fold. This ratio uses an extrapolated old time.

The completed two-mean term on the same screens has 78 nonzero placements among 91. Its fused integral took 11.31 CPU seconds on the original axis and equals the sum of three independently integrated contributions. This is a concrete cost qualification. None of the computed periods is a physical anomaly coefficient. A8 supersedes the full cluster forecast. The initial methods draft is in the outbox and its interpretation of the seven-field test is under audit.

**Replay.** From track A, use the project Python with `-X utf8 -B` on the following scripts under `work/`, in order: `A0007_interval_master.py`, `A0007_horner.py`, `A0007_hermite.py`, `A0007_polarized.py`, `A0007_reconstruct.py`. The stored exact Hermite and open-moment receipts are read by later controls. `A0007_means.py` checks the completed-square extension. Timings are machine-dependent.

| Input or receipt in work | SHA-256 |
|---|---|
| A0006-primitive-cost.json | e217c5ec9a4f26f02e672d353f503cfa58f12637aabd162f98c3f6676d111437 |
| A0007-horner.json | 113e52baea73b5aa94aacb866f3894ad895647a62e9312220bcd5ab81d0f59e5 |
| A0007-hermite.json | d60dbbf7a4fe00aacd9a1806086b0505bf8adad5463c2b1a0f66641d4847efbd |
| A0007-polarized.json | 7e707203b9ad87e5b07099411c8174dca67b300130e0a8b6107da42e6937d898 |
| A0007-reconstruct.json | c60ad461bd14370b09ca08753b92f30b8698a26269a1394583b3c1b5d095e4e1 |

