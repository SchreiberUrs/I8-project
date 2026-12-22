# Three hard slots act on one effective supergravity state

21 November 2026, 01:20 UTC. On the nine-leg Ward simplex, the two fixed hard slots and the seventh residual slot can be replaced by triples of physical polarizations chosen for each of the other six physical states. The replacement is an explicit linear map onto one effective 256-state multiplet. I classified its image at every physical species and normal-charge profile of the three hard legs. Of 468 candidate profile/irreducible-sector pairs, **409 occur and 59 vanish**. This is an exact statement about the linear Ward witness at the stated kinematics. It supplies a new classical dictionary for the lower detector.

## The three-slot map

Place the three special slots first and the six equal spatial slots last. Rescale the hard spinor columns as in Memo 66. The two spinor rows are
\[
             l_1=(1,0,1;1^6),\qquad l_2=(0,1,-6;1^6).
\]
Write \(W\) for the spatial zero-sum five-space. A one-flavour solution is \(l_1\wedge l_2\wedge\alpha\), \(\alpha\in\Lambda W\). With one specified occupied hard slot \(i\), its coefficient on the six spatial slots is \(c_i\,\mathbf1\wedge\alpha\), with \(c=(1,-1,7)\). With two occupied hard slots it is \(c_{ij}\alpha\), with \(c_{12}=1,c_{13}=-6,c_{23}=-1\). Zero or three occupied hard slots give zero. These six integers are the spinor brackets with the spatial ray or between two hard rays. All three single slots give the same spatial tensor up to scale, and so do all three pairs.

In the eight-flavour product, for hard Fock masks \(A_1,A_2,A_3\), require each flavour to occur once or twice. The effective mask \(B\) consists of the flavours occurring twice. A valid triple maps to precisely the \(B\) coordinate, with the product of the eight minors and the exterior reordering sign. Normalize by the canonical hard masks \((0,255,B)\), so this triple maps to the coordinate vector \(B\) itself. The cross signs between soft and hard flavours depend only on the per-flavour hard counts. Consequently this proportionality holds on **every tensor of the six soft states**, including superpositions of their coordinate monomials. Different replacements can be made for different choices of the six pure polarizations at the same witness. In effective degree \(m=|B|\) the hard normal doubled charges sum to \(4-m\).

The map has exactly \(6^8=1,679,616\) nonzero raw Fock coefficients: each flavour chooses a singleton or pair of the three hard slots. The replay checks the normalization on every one of the 256 effective masks. The underlying rank-three momentum conservation makes the sum of the six parallel soft momenta null. In this sense the hard map is a component form of the unique four-leg linear Ward tensor on three hard momenta and the balancing null ray. No four-leg *quantum* value enters.

## Physical image

Use the transverse \(\mathrm{Spin}(7)\) that fixes the normal two-plane and the three-plane kinematics. In normal degrees \(m=0,1,2,3,4\), and then in reverse for \(m=5,6,7,8\), the effective irreducibles and dimensions are:

| \(m\) up to conjugation | Physical components |
|---:|---|
| 0 | metric scalar \(1\) |
| 1 | gravitino spinor \(8\) |
| 2 | metric vector \(7\), form adjoint \(21\) |
| 3 | gravitino spinor \(8\), gamma-traceless vector-spinor \(48\) |
| 4 | metric scalar \(1\) and symmetric traceless \(27\), form vector \(7\) and three-form \(35\) |

Realize the eight creation operators as the spinor \(\Lambda^\bullet\mathbb C^3\) of \(\mathrm{Spin}(7)\). On it take simple raising operators \(a_1^\dagger a_2,\ a_2^\dagger a_3,\ a_3^\dagger(-1)^N\) and their transposes for lowering. Extend these by the exterior derivation to the one-site states. Integer nullspaces give the highest vectors; successive lowerings give integral basis columns of each listed representation. Each basis has its Weyl dimension, the combined basis has full rank in every degree, and the largest absolute basis entry is two. The usual vector, symmetric square and third exterior power of the nine-dimensional little-group vector identify the indicated field species. [Physical Fock basis](ward_physical_fock.py).

For each unordered three-leg species/normal-charge profile, include all assignments to the three hard slots. There are 248 profiles at effective degree zero through eight. Their spans are \(\mathrm{Spin}(7)\)-stable: the hard-slot determinant formula commutes with simultaneous flavour basis change up to the determinant character, which is trivial on \(\mathrm{Spin}(7)\). Direct evaluation checks the three raising operators in eight distinct degree triples as a sign control. The effective decomposition is multiplicity-free. A nonzero projection therefore supplies the entire indicated simple summand. The two independent primes 65521 and 1009 identify the same 409 positive projections; the integral source bases and nonzero modular coefficients certify the characteristic-zero occurrences.

For each of the remaining 59 combinations, contract the exact integer hard map with one highest covector of the proposed output and all physical basis triples in all distinct slot orders. Each covector is cyclic in the dual irreducible. **All 806,834 tested integer coefficients vanish.** Nine additional controls, one in each effective degree, give nonzero coefficients. The absolute intermediate sums are bounded by \(6^8\,7^8\,2^4<2^{63}\). This completes the list of absences at the witness. For example a triple of pure metrics produces only metric components at even effective degree. At effective normal degree four several all-metric profiles produce both the scalar and the traceless 27. A three-form component requires a different hard profile. [Hard map and positive projections](ward_triplet_image.py), [main receipt](ward-triplet-image-65521.json), [second prime](ward-triplet-image-1009.json), [integral zero tests](ward_triplet_exact_zeros.py), [zero receipt](ward-triplet-exact-zeros.json).

## Using the image in a calibrated product

For a fixed six-soft species/charge profile, compute the tariff of each permitted pure hard triple. For each required effective irreducible, take the cheapest hard profile whose image contains it. The maximum of these few prices suffices for the entire effective degree. Then maximize over the pure soft profiles needed at a given six-site occupation pattern. This order of the minimum and maximum is justified by the identity for an arbitrary six-soft tensor and the multiplicity-free hard image. A classical calibration dual can select from all these elementary products at its original capacity. Full rank at the conserving witness transfers to ordinary generic momenta; the pointwise hard replacement formula is required only at the witness. The complete numerical forecast established so far remains Memo 66's \(3.29815\times10^{15}\) worker-seconds. Repricing this larger physical family needs the individual whole-product rates, which are being enumerated. [Hard-image price replay](simplex_triplet_image_price.py).

