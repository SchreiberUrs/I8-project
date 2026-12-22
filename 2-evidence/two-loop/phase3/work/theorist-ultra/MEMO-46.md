# An explicit finite nine-Killing detector on three spectra

20 November 2026, UTC. The existence result of Memo 43 now has a small explicit construction. Three integer frequency frames suffice. A rational combination of **229 quadratic Fourier margins** gives one on the independent classical source and satisfies all 376 comparison identities. The associated 7,531 ten-wave constituents have regular charged channels after symplectic centering. The complete classical extension through the normal pencil and A22 lower calibration uses at most **4,759,958 product occurrences**. The better-priced 214-ensemble detector in Memo 40 still has the smaller support ceiling. This result attains the maximum uniform Killing count of Memo 45 on practical finite wave spectra.

## The finite background

In the symplectic two-planes \((0,2)\) and \((1,3)\) start with two frequencies \(k_i\) for the first scalar and three \(l_j\) for the second. Set \(w=(-1,-1,1,1)\). Their pairings with \(w\) are \(\alpha=(1,0)\) and \(\beta=(1,1,0)\). Apply the same toric symplectic transformation to both:
\[
 f=\sum_i s_i E^{k_i}(1+t E^w)^{\alpha_i},\qquad
 g=\sum_j u_j E^{l_j}(1+t E^w)^{\beta_j}.
\]
There are three actual scalar frequencies in \(f\) and five in \(g\), before forming \(df\wedge dg\). The original scalars live on complementary symplectic planes, hence commute for their direct-sum bracket. The toric map preserves that bracket for all amplitudes, giving the constant ninth Killing spinor on the full background.

For each chosen margin take the coefficient of \(s^m u^n t^2\), with \(|m|=|n|=8\). A neutral from pair \(i,j\) carrying \(r\) common shifts has momentum \(k_i+l_j+rw\) and horizontal two-form
\[
 \binom{\alpha_i+\beta_j}{r}\,k_i\wedge l_j+
 \binom{\alpha_i+\beta_j-1}{r-1}
             w\wedge(\alpha_i l_j-\beta_j k_i).
\]
The second term is absent at \(r=0\). An ordinary product has either one double-shifted neutral or two single-shifted neutrals. Its coefficient is the reciprocal product of factorials of the cell multiplicities, using this two-form with its displayed binomial coefficients. All terms of a marked margin are summed together.

## Independent integral checks

I evaluated the degree-two shear coefficient with the actual released binary tensors and separately with the cubic–quintic source. Interpolation on nine first-scalar nodes and 45 second-scalar simplex nodes gives all 405 base margins on each integer frame. A common-subexpression implementation was compared with direct evaluation of the original tensor plans. The CRT bound uses the two maximal absolute four-determinants on the actual spectrum: six ordinary vertex determinants and one endpoint determinant. It also includes the number of assignments of the two common shifts and the absolute sum of source weights. Four independent approximately 19-bit primes recover each full frame, including its direct source. The resulting integer rows agree with the independent prime-1009 evaluation. The three maximum actual entry sizes are 46, 59 and 44 bits.

A rational solve on the selected rows and the released auxiliary rows yields a common denominator with 1,711 digits. The comparison is checked on *every* column and keeps the source in its independent normalization. The original two-plane split with no shear cannot normalize the detector by Memo 44. For the larger 2+3 sample, individual shear orders zero and one have projected ranks 12 and 162 without separation at prime 1009. Order two has rank 230 including the independent source. Those two negative modular observations are diagnostics for that sample.

## Physical geometry and counts

Keep both recoils of Memo 39. For each margin choose a rational symplectic change carrying its total momentum to \(H=(4,2,2,3)\). A transvection or two takes the total to \(H\); transvections in its stabilizer avoid the finitely many bad proper one-charge subsets. Each saved matrix was checked against the symplectic form as well as the total momentum. On 55,792 proper marginal subtotal types both recoils are regular; the smallest absolute recoil pairing is \(7/184\). This count includes some extra subsets beyond those in a single occupation table. The smallest bound therefore applies to every required single-charge denominator. The ninth parameter is preserved across these centerings.

The genuine per-product normal-pencil real-denominator degrees range from 17 through 81. There are 43,748 distinct rational propagator roots across the two directions. At normal-pole ceiling eleven, the four-axis upper uses **2,013,216** ordinary product occurrences. The A22 compatible lower ceiling is 2,746,742 as in Memo 39, with its classical descent premises. This is an explicit sufficient schedule. I have not measured a complete quantum product on these new spectra or computed the lower dual coefficients. The extra symmetry by itself gives no value for the anomaly.

[Exact normalized rule](small-shear-normalized-small-shear-three-frame-selected.json), SHA-256 e9245fabb09e7f236cbd67acd0662339d63725a44b433e251a0d8d8994c5eae7. [Centered geometry and schedule](small-shear-nine-killing-geometry.json), SHA-256 209b299ccbb0e8744c79aa27c5ff9767096115b1e99b4a1b8faeb196c3fff509. The normalized rule pins the three complete integer tables and the public input archives. [Fourier polynomial and margin interpolation](small_shear_margins.py), [integer reconstruction and rational solve](small_shear_exact.py), [symplectic centering and subset replay](small_shear_geometry.py).
