# The five-plane rank-four ideal brings the forecast to 1.71235 quadrillion worker-seconds

21 November 2026, 05:45 UTC. At nine particles the five-plane Ward body has 441,967 horizontal labels. **At most 4,830 independent labels can vanish on every ordinary four-plane.** The complete forecast falls to **\(1.7123454537\times10^{15}\) worker-seconds**, with **1,999,676 lower and 65,276 upper products**. The saving relative to Memo 90 is \(4.8172693138\times10^{14}\) worker-seconds. This reduction concerns the lower classical calibration required for a quantum measurement.

On the five-plane incidence of Memo 89, the locus of at most four momentum directions is defined by the maximal minors of \(E_0\to W\), with ranks \(n-1\) and five. For \(n\le5\) it is the whole space. For \(n\ge6\) its ideal has the Eagon–Northcott resolution in the expected codimension \(n-5\), by the pencil count of Memo 90. The ordinary rank-four locus is dense in its support. Indeed equality in that dimension count requires all legs nonzero and a generic annihilating pencil. Tangency to the Klein quadric costs a parameter, a wholly isotropic pencil costs three, and lower momentum rank adds choices of the pencil over the same point. The entirely zero stratum with arbitrary \(\omega\) has dimension at most \(5n+5<6n+5\). With only two opposite nonzero legs there are at least four zero legs to absorb the exceptional conserving dimension. For a generic pencil, its perpendicular is a nondegenerate four-space; the general tuple on its null quadric has independent conserving differentials and spans that space. It gives a smooth point of the determinantal locus: keeping the unique kernel pencil provides local inverse coordinates wherever a rank-four minor is a unit. These points are dense on every top component. Cohen–Macaulayness and generic reducedness then give the reduced ideal. Vanishing of an ordinary contact on rank four is sufficient for membership.

The ideal resolution in position \(i=0,\ldots,n-6\) has
\[
      \Lambda^{5+i}E_0\ \otimes\
      \mathrm{Sym}^i W^*\ \otimes\det W^* .
\]
Here \(\det W^*=(\det L)^3\mathcal O(1)\). The first factor is \(\mathrm{sgn}_{S_n}\otimes\Lambda^{n-6-i}E_0\). The Pfaffian division on the boundary fibre in Memo 90 applies with this new last homological index. Division preserves rank-four membership because the general point of each component has nondegenerate \(\omega\). The same codimension count over generic boundary \(D\) makes the restricted ideal resolution exact there. After \(k\) forced divisions the line degree on the full projective incidence is \(21-2k\), with determinant power \(7-k\). The crossed Koszul and Bott calculation gives the following intervals before polarization.

| Particles | Full five-plane labels | Labels in the rank-four ideal |
|---:|---:|---:|
| 6 | 132 | 2 |
| 7 | 2,413 | 36 |
| 8 | 38,215 | 370–953 |
| 9 | 441,967 | 2,071–4,830 |

All intervals count the horizontal section model. The upper endpoints suffice for the forecast. [Ideal and boundary calculation](five_plane_rank_four_ideal.py), [per-sector groups](five-plane-rank-four-ideal.json).

For each five-plane internal angular component already purchased at rank four, only the rank-four ideal can contribute to its remaining body. For the native branch the spin is preserved. On the absolute branch, restriction of a seven-normal spherical type \((a,b)\) to the six normals perpendicular to the new tangent can contain \((u,v)\) only for \(a\ge u\ge b\ge v\). Thus if the rank-four stage detects \((u,v)\), every possible source whose restriction reaches it has also been detected. Once a component is bought at rank five its remaining body is zero.

There is a second simultaneous bound. The rank-four image of the five-plane body satisfies all previous four-plane, three-plane and helicity constraints. Add to that image only the five-plane ideal components still undetected at rank five. The smaller of these bounds on the body can be added to the first normal derivative in its kernel and the final quartic term of Memo 90. At nine particles the absolute ideal contributes at most **147,124** polarizations before stage tests, compared with more than six million in the unconstrained five-plane body. The resulting initial nine-field absolute ceiling is **1,905,542**, down from 2,106,649. At the nine-field rank-four weight-two stage the complete lower residual falls to **246,425**. The last rank-six weight-two stage retains 31,363 products.

The lower graphs cost \(1.6110660887\times10^{15}\) worker-seconds, upper graphs \(9.7972710565\times10^{13}\), and common periods \(3.3066543845\times10^{12}\). The physical tariffs and matching assumptions are unchanged. Neither an actual calibrated lower dual nor the normalized anomaly has been calculated. [Complete schedule](five-plane-ideal-allocation.json).
