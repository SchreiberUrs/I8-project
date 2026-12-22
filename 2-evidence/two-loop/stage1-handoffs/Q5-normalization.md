# Q5 handoff - M-theory coefficient check

Verdict: established physical normalization target; comparison to the audited quintic/functional remains open.

Chester-Pufu-Yin, arXiv:1804.00949v3, equations (1.1)-(1.3), writes the four-supergraviton amplitude divided by the Einstein tree as

1 + ell_11^6 stu/384 + ell_11^12 (stu)^2/491520 + nonlocal loop terms + higher local terms.

Their footnote 9 explicitly fixes 2 kappa_11^2=(2 pi)^5 ell_11^9, whereas the common membrane/Polchinski convention is 2 kappa_11^2=(2 pi)^8 ell_p^9. Therefore ell_11=(2 pi)^(1/3) ell_p. In the latter units the coefficients are pi^2/96 and pi^4/30720. Their ratio is exactly 3/10. EXACT-CHECKS.py verifies the rational coefficients and 1/384^3=1/56623104; in common units the cubic target is pi^6/884736. These are coefficients of amplitude ratios, not literal coefficients of an unspecified R^4 tensor contraction.

For C wedge I8 independently: Haupt-Lukas-Stelle, arXiv:0810.2685, equations (2.9)-(2.15), defines beta_HLS=(2 pi)^(-2)(kappa_11^2/(2 pi^2))^(2/3), X8=(p1^2/4-p2)/48=-I8, and S_GS=-(2 pi)^4 beta_HLS/(2 kappa_11^2) integral C wedge X8. In common ell_p units beta_HLS=(2 pi)^2 ell_p^6, so the coefficient of C wedge I8 in THAT action convention is +T_M2=+1/((2 pi)^2 ell_p^3), or +(2 pi)^6 ell_p^6 inside the overall 1/(2 kappa_11^2). The classical C G G term there has coefficient -1/6. Magnetic-dual and orientation signs must be transported coherently to the project's convention. This is brane-inflow normalization, not a proof of a bulk two-loop supersymmetry anomaly.

The project defines I8 in some places as the raw trace polynomial X8_raw=tr R^4-(tr R^2)^2/4, while the normalized class is I8=-X8_raw/[192(2 pi)^4]. Consequently beta in the project is not automatically the amplitude coefficient. Its papers explicitly require only a nonzero conversion from the characteristic seed to the calibrated extremal quintic. A proposed cancellation must determine that conversion, plus loop measure, kappa, kinetic residue, ghost and functional normalizations, and then compare exact characteristic-zero values. The residue 950 modulo 1009 is a nonzero fingerprint, not an anomaly coefficient or a physical sign.

Sources: https://arxiv.org/abs/1804.00949 (eqs. 1.1-1.3, footnote 9); https://arxiv.org/abs/0810.2685 (eqs. 2.9-2.15).

Strategy reflection: normalization is a cheap and necessary gate. Matching the known 3/10 ratio does not fix the absolute scale needed for a two-loop cancellation claim.
