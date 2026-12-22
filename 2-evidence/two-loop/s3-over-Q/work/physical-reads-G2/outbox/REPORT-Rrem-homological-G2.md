# FOLLOWUP-004: the homological inputs of R_rem = 0 (stage 8 §§4–5) (G2, Opus)

Agent G2, 27 Nov 2026, 06:15Z–06:45Z. I did not open `work/physical-reads-F/`, and I did not use 9/512 or any residue. Scripts: `rrem_s5.py`, `rrem_ce.py`, `rrem_modules.py`, `rrem_weights.py` (earlier). All are my own code; no project script was replayed.

Labels:
- **checked**: computed with my own code.
- **re-derived (argument)**: I reconstructed the argument myself.
- **reported**: taken from the source without my own check.

## 6 (G2 only). §5 rank 3 → 5 and the CE exclusion — checked

- **Detector** [checked, `rrem_s5.py`]. Construction, from my reading of §5:
  - Seven vector positions: the merged vector Z_ij x_j − Z_ji x_i, the two merged spectators x_i and x_j, and x_k, x_k, x_m, x_m.
  - Each position is paired with one covector from U = h_i + h_j, V = h_k, W = h_m: 3⁷ = 2187 assignments.
  - The two spectator slots are antisymmetrized. The sum runs over the six merged pairs and both orders of the remaining packets.
  - The result is projected to degree (2,2,2,2) in the four momenta.
  
  Results:
  - **28** assignments are nonzero, and their span has **rank 3**.
  - Adjoining T₍₂₂₎ = det Z·P₍₂₂₎ and T₍₄₎ = det Z·P₍₄₎ raises it to **rank 5**. I also checked T₍₂₂₎ − T₍₄₎ = (det Z)².
  - On the 2-dimensional quotient, the physical read −8(det Z)² equals **−8·T₍₂₂₎ + 8·T₍₄₎** with zero residual. The coefficients are unique, and the read is not in the primitive span by itself.
  - That is the coordinate-free content of the stage-8 rows and determinant −162. In my own quotient coordinates the 2×2 minor is −18. The value −162 is coordinate-dependent and is not reproduced.
- **CE exclusion** [checked, `rrem_ce.py`]. Construction:
  - Symbols c_O = det(a,k₁..k₄)·Σ_{φ∈O}∏ᵢ xᵢ·k_{φ(i)} for the orbits O of fixed-point-free maps {1..4} → {1..4} under simultaneous relabeling. There are **6 orbits**: two permutation orbits, of sizes 3 and 6, and four with repeated targets, of sizes 12, 12, 24, 24.
  - My own δ_V: the vector bracket ((x_i·k_j)x_j − (x_j·k_i)x_i, k_i+k_j) with sign (−1)^{i+j−1}, plus the form action a′ = (x_j·k_F)a − (x_j·a)k_F with sign (−1)^j.
  - Evaluated on 12 random rational divergence-free configurations with total momentum zero.
  
  Results:
  - **Both permutation-orbit columns vanish identically.** So T₍₂₂₎ and T₍₄₎ are separately closed, and B's c₅ block det(a,k)·(P₍₂₂₎ − P₍₄₎) is closed.
  - **The four repeated-target columns have rank 4**, so their coefficients must vanish.
  - Control: with the opposite module sign the six columns have rank 6, so no closed symbol exists; this fixes the convention.
  - The specific minor 5669268480 is not reproduced, since the fields differ.

## 5. Exhaustiveness of the §5 list — re-derived (argument), with the computation above

On the two-metric merged terms, an allowed quartic primitive contributes a polynomial with three properties:
- it is SL(5)-invariant;
- it has GL(4) weight zero on the four-plane after the volume tensors are substituted;
- it is multilinear in the seven vector positions.

A product of a volume and a dual volume is a determinant of pairings (FFT for SL(n)). So after reduction every term is a product of pairings ⟨covector, vector⟩. Multilinearity puts each of the seven vector positions in exactly one pairing.

The only covectors on the four-plane are U, V and W. The merged momentum is h_i+h_j, and the h-dependence of the three-spectator part of Y is also a combination of these. Weight zero forces exactly seven covector factors. Hence every value is a combination of the 3⁷ assignment monomials. Antisymmetry in the merged spectators and evenness of the packets give the stated symmetrizations.

This covers primitives that depend on individual spectator slots, because the slots enter only as vector positions. A single trace over all six spectators would give a smaller list and would be unjustified, as stage 8 notes. The computed list is exactly this one: 28 nonzero, rank 3.

## 2. Module facts — checked by direct computation (exact linear algebra mod 2³¹−1), plus standard arguments

- **Identifications** [checked by reading the differential]. The holomorphic differential sends b ↦ hb into the γ slot and μ ↦ h·μ into the ν slot (`insertion_map.check_chain`). The dual complexes are therefore:
  - R → R⁵, 1 ↦ h: cokernel **M_μ = R⁵/Rh**;
  - R⁵ → R, v ↦ h·v: kernel **M_γ = ker(h·)**, cokernel **M_b = R/(h)**.
- **Hilbert functions**, d = 0…4 [checked]. They agree with the stated resolutions:
  - M_μ: 5, 24, 70, 160, 315, as for 0 → R(−1) → R⁵;
  - M_γ: 0, 10, 40, 105, 224, as for the truncated Koszul resolution;
  - M_b: 1, 0, 0, 0, 0.
- **Generators and Betti table of M_γ** [checked].
  - In degrees 1–3, the Koszul syzygies k_ie_j − k_je_i span the whole kernel: ranks 10, 40, 105.
  - The Koszul homology Tor_i(M_γ, Q)_j gives β = (0,1,10), (1,2,10), (2,3,5), (3,4,1).
  - So M_γ has a linear resolution, regularity 1 (generated in degree one) and projective dimension 3, hence depth 2. It is the second syzygy of the residue field.
- **Regularity of M_μ and M_b** [checked as reasoning].
  - M_μ: h·: R → R⁵ is injective, so the resolution has length 1; regularity 0, depth 4.
  - M_b is the residue field: Koszul resolution, regularity 0.
- **External tensor product**: regularity u·0 + g·1 + s·0 = g [proved]. Over a tensor product of polynomial rings over a field, Tor^{R⊗S}(M⊠N, k) = Tor^R(M,k) ⊗ Tor^S(N,k) (Künneth), so the Betti degree shifts add. Depths also add (used in stage 9).
- **Filter-regularity and end H_r ≤ g + r** [re-derived (argument); the Caviglia citation is reported; not computed].
  - Off the joint origin, some slot has nonzero momentum. M_μ and M_γ are locally free there, of rank 4, and M_b vanishes. Eliminating that slot's five coordinates turns the five total-momentum forms into a regular sequence.
  - So positive Koszul homology has finite length, i.e. the forms are filter-regular.
  - Caviglia Cor. 4.7 says the regularity does not increase under quotients by filter-regular linear forms. Inductively that gives end H_r ≤ g + r.
  - I did not compute these Koszul homologies for the four-leg module (20 variables).

## 3. The SL(5) volume-counting criterion — re-derived (argument)

By the first fundamental theorem for SL(5), invariants of vectors and covectors are generated by pairings, determinants of five vectors and determinants of five covectors. A lower and an upper volume together reduce to a determinant of pairings.

In a term of multidegree (u,g,s,l,t,r = 0, d):
- the covector-type factors are the d momenta and the g one-form polarizations;
- the vector-type factors are the u vector polarizations and the l antisymmetric b-spectator slots.

Invariance needs C − V = 5j with j upper volumes on covectors, so j = (d + g − u − l)/5, as in stage 8.

On the generic part of the support, with s scalar-support slots at zero momentum and conservation, at most R₀ = 3 − s momentum directions are independent. A five-covector determinant with more than R₀ momentum entries vanishes. So each volume needs at least 5 − R₀ one-form polarizations, and these are distinct, since each polarization enters linearly. The l antisymmetrized spectator slots must pair with l linearly independent covectors, so at least l − R₀ of those are further one-form polarizations.

The needed count is therefore j(5−R₀) + max(0, l−R₀). If it exceeds g, every invariant vanishes. The arithmetic for the seven admissible rows is checked (`rrem_weights.py`, earlier report).

## 4. Equivariant polynomial primitive — re-derived (argument)

At fixed engineering and diagonal weight, each local jet space is a finite-dimensional rational representation of the reductive group SL(5) × torus. In characteristic zero the Reynolds projection ρ onto invariants exists and commutes with every equivariant linear map, in particular with the differential. If ω is invariant and ω = dη, then ω = ρω = d(ρη), and ρη is an invariant primitive in the same finite polynomial space. No division by momenta occurs.

## 1. Shifted valence four — re-derived (argument); inputs reported

The logic of stage 8 §4:
1. The release representative's body is quartic, with at least four curvature or flux factors.
2. Its linear gauge variation therefore vanishes modulo a divergence, and the ghost Euler derivative of the Noether defect starts at physical degree four.
3. The strict free Koszul–Tate splitting lets φ*B start with three fields, so the shifted valence is four.
4. Lower terms of higher antighost j ≥ 2 are removed inductively: δa_j = 0 mod d is solved with a primitive of antighost j+1, and the full differential is subtracted.
5. The moving-ghost coefficients use strict acyclicity.
6. For constant ghosts the class lies in H_j(δ|d). This is zero above 4 and spanned by undifferentiated ghost antifields at j = 2, 3, 4, of weight ≤ 3 ≠ 8.

I followed this logic. The free characteristic cohomology H_j(δ|d) (Cioroianu–Diaconu–Sararu (23), (26)–(28)) and the weight table of the ghost antifields are **reported**, not computed by me.

## Status of R_rem = 0 after this round

- **Checked by me:**
  - source cancellation;
  - I₂ table: metric–metric and mixed, all rows, three packets each;
  - (2,2,2,2) projection;
  - §4 weight table;
  - §5 rank 3 → 5 and unique (−8, +8);
  - CE exclusion;
  - Hilbert functions and the M_γ Betti table.
- **Re-derived as arguments:** §5 exhaustiveness, the SL(5) criterion, the equivariant primitive, and the logic of shifted valence four, filter-regularity and the regularity of tensor products.
- **Reported:** H_j(δ|d) and the ghost-antifield weights, and the Caviglia corollary as a cited theorem.

K_read = −8βκ_seed and c are unaffected.

Under human direction. No helper agents were used.
