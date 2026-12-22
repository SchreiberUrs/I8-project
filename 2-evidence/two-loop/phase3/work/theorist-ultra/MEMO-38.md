# Exact fixed-momentum calibration on the two pure-form charts

20 November 2026. The 286 zero-volume polarization changes selected in Memo 36 give a single **rational** rule which vanishes on all 2,400 tested nine-form columns and all 256 tested one-metric columns. No recoil or Fourier weight changes. By Memo 35 the two-metric nine-field sector vanishes identically on these seeds. In particular this one rule removes all 6,031 individually enumerated contractions from the three witness families. The ambient nine-field space is larger. These statements concern the classical upper extension.

For ensemble \(i\), axis \(j\), let \(r=4i+j\). The file below lists the selected \(r\) and a rational number \(c_r\) for each. Replace its sixth-charge covector by
\[
  \theta_j+c_r\,\delta\theta_{ij},\qquad
  \delta\theta_{ij}(H)=\delta\theta_{ij}(v_j)=0.
\]
The function ann in pure_form_charged_chart.py fixes the representative. Unlisted rows use the original \(\theta_j\). The strict six-charge determinant is unchanged and every free partner remains a pure three-form. The same change in the two signed orientations preserves their equality on the plane of Memo 36. The weighted source remains one in the original strict normalization.

I regenerated the integral contractions at all 214 ensembles. After keeping each axis denominator, a 286-square nonsingular minor over the rationals determined the 286 coefficients. The resulting integer product equality was verified on **all 2,656 columns**, including 2,370 outside the square. Reducing the saved fractions mod 1013 also reproduces the independently built modular identity on every column. All 286 coefficients are nonzero, on 73 ensembles; their common denominator has 35,988 digits. The generation and rational check took 1,034 seconds. This is the classical coefficient computation.

- [Exact coefficients](clebsch-pure-form-exact.json), SHA-256 ef113b9e1df39ed107fef115022b22ee16a83ddba6f1ddf51cc4d21a43542900.
- [Rational replay](pure_form_exact.py), invoked with argument 214, regenerates the identities without writing a result unless requested.
- [Modular row selection](clebsch-pure-form-1013.npz), SHA-256 15855259e8aace417967ce2b8f9055eb5beb474f77cdb0d3278d423381b655fb.
- [Cost forecast](COST-FORECAST.md) gives the upper and lower two-loop tariffs separately, with the status of the lower assumption.

The packed rule uses 856 coefficient observations and 10,156 elementary products. Keeping small external waves and applying the large coefficients after the loop integrations gives 1,142 coefficient observations and 12,722 products. I use the latter implementation for estimating quantum work. An independent question is whether a different continuation can remove the dependence on *every* ambient primitive at once. I am testing a pencil of rational split normal planes whose projector poles are disjoint from the classical propagator poles.

