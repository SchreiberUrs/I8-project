# REPORT — FOLLOWUP-004: the homological inputs of R_rem = 0 (stage 8 §§4–5)

Physical-reads auditor (Fable), I8, 27 Nov 2026, from 06:16Z. Written only in `work/physical-reads-F/`; other agents' folders unopened. No residue or
target value used. Labels: **re-derived** (own argument or own code), **checked** (computation that could have failed), **literature** (a standard
theorem I cite but did not prove), **reported** (taken from stage 8, not re-derived). Item 6 is assigned to G2 only. My own rank 3 → 5 and CE exclusion
are already in REPORT-Rrem-complete-F and its addendum.

## Verdict

| Item | Status |
|---|---|
| 1. Shifted valence four (antighost induction) | **not re-derived** (reported); only the bookkeeping remark in §1 below |
| 2. Module facts, regularity, filter-regularity, end H_r ≤ g + r | **re-derived** for the module identifications, linear resolutions and regularities (proof + exact rank checks); filter-regularity **re-derived** (argument); the regularity drop under filter-regular quotients and the Koszul-homology end bound: **literature** (Caviglia Cor. 4.7 and standard regularity theory), plus a direct check of the bound in the g = 1 case |
| 3. SL(5) volume-counting criterion | **re-derived** (argument from the first fundamental theorem for SL(5), which is literature) |
| 4. Equivariant polynomial primitive | **re-derived** (Reynolds-operator argument) |
| 5. §5 exhaustiveness | **re-derived** (argument), given stage 8's slot content |

Nothing found contradicts stage 8. The only part of R_rem = 0 not re-derived in this line of work is item 1, the ambient normalization. K₅ and c are unchanged.

## 1. Shifted valence four (not re-derived)

I did not reconstruct the H_j(δ|d) induction or the classification of the free characteristic cohomology of the three systems (Cioroianu–Diaconu–Sararu
(23)–(28), reported). One bookkeeping remark (re-derived): in the twisted quintic read only source-free, antifield-free inputs (μ packets and Y) are used,
and Y cancels the twelve source contributions for every value of the source coefficients (REPORT-Rrem-F §1). So the antighost-one term φ*B never enters
the measured number. Valence four is needed to make the normalized quintic free-closed (item 4 and §4's class argument); it is not needed for the
contraction itself.

## 2. Module facts

**Identifications (re-derived).** Per slot, after the spectator Koszul reduction, the holomorphic dual complexes are two-term complexes of free modules
over R = Q[h₁,…,h₅], with differential given by multiplication by the momentum:
- μ/ν: ν^∨ = R → μ^∨ = R⁵, f ↦ f h. It is injective, so H = coker = **R⁵/Rh = M_μ**, and the ν side has zero cohomology.
- γ/b: γ^∨ = R⁵ → b^∨ = R, v ↦ h·v. So H(γ) = **ker(h·) = M_γ** and H(b) = coker = **R/(h₁,…,h₅) = M_b** (the residue field k, supported at h = 0).

**Resolutions and regularity (re-derived, checked).** The Koszul complex K(h;R) is exact except H₀ = k, because h₁,…,h₅ is a regular sequence
(literature). I checked this degree by degree by exact elimination mod 2³¹−1 for all total degrees d ≤ 7 (`code/modules.py`). Consequences:
- M_b = k has the linear Koszul resolution, so reg = 0.
- M_γ = ker(K₁ → K₀) = im(K₂ → K₁) is the second syzygy of k, with linear resolution 0 → K₅ → K₄ → K₃ → K₂ → M_γ → 0. It is generated in degree one,
  so reg = 1. Hilbert function by direct rank computation: 0, 10, 40, 105, 224, 420, 720 for d = 0…6, matching 5·C(d+4,4) − C(d+5,4).
- M_μ: 0 → R(−1) → R⁵ → M_μ → 0 is a linear resolution, so reg = 0. Hilbert function 5·C(d+4,4) − C(d+3,4).
- Away from h = 0, M_μ (split cokernel of a unimodular column) and M_γ (kernel of a surjection onto R) are locally free of rank 4 (proved).
- For an external tensor product over disjoint variable sets, the tensor product of minimal free resolutions is a minimal free resolution, so regularities
  add. Hence reg M = 0·u + 1·g + 0·s = **g** (proved).

**Filter-regularity (re-derived).** The conservation forms are ℓ_c = Σ_slots h^{(slot)}_c, c = 1…5. Take a point of the support other than the origin.
Since M_b is supported at h = 0, some μ- or γ-slot j has h^{(j)} ≠ 0 there (if u + g ≥ 1). Near that point M_j is free and the ℓ_c are of the form
h^{(j)}_c + (other variables). So they are a regular sequence on M localized there: eliminate h^{(j)} = −Σ_{other} h. Hence every successive ℓ_c is a
nonzerodivisor on the punctured spectrum, i.e. the sequence is filter-regular. The case u + g = 0 (all slots scalar-supported) has support only at the origin.

**Bounds (literature + check).** For a filter-regular linear form, reg(M/ℓM) ≤ reg M (Caviglia Cor. 4.7, literature). The standard consequence for
Koszul homology on a filter-regular sequence of linear forms is that H_r for r > 0 has finite length with end H_r ≤ reg M + r (literature). Direct check in
the smallest nontrivial case (one scalar-supported slot and one γ slot, g = 1): H_r = Tor_r(k, M_γ) is K_{r+2} ⊗ k, concentrated in the single internal
degree r + 1 = g + r. That is the bound, with equality (re-derived from the checked exactness). With two torsion-free slots, Tor₁(M_μ, M_γ) =
ker(M_γ(−1) → M_γ⁵) = 0, so positive Tor vanishes there (re-derived).

## 3. The SL(5) volume-counting criterion (re-derived)

Inputs: the first fundamental theorem for SL(5) (literature). Multihomogeneous polynomial invariants of vectors v and covectors w are spanned by products of
pairings ⟨w,v⟩, lower volumes [v₁…v₅] and upper volumes [w₁…w₅]. Also [v₁…v₅][w₁…w₅] = det(⟨w_i,v_j⟩) (re-derived, elementary), so every monomial can be
rewritten with volumes of one kind only.

Argument. Count covector entries (d momenta and g one-form polarizations) against vector entries (u polarizations and l antiholomorphic spectator directions;
the real spectator t is a scalar). A nonzero monomial has j = (d + g − u − l)/5 upper volumes when j ≥ 0, which holds in all seven rows. Multilinearity puts
each polarization in exactly one place, while momenta may repeat. On the generic part of the support at most R₀ = 3 − s momenta are independent: four slots
with total momentum zero, and s slots supported at h = 0. An upper volume vanishes unless its five covectors are independent, so each volume needs at least
5 − R₀ one-form polarizations. The l spectator directions enter only through the antisymmetric common wedge. Pairing them needs l independent covectors, so
at least l − R₀ further polarizations, distinct from those in the volumes (each polarization appears once). If j(5 − R₀) + max(0, l − R₀) > g, every
monomial vanishes on the generic support.

Each slot module is torsion-free on its support (M_μ, M_γ; M_b is a point), so a polynomial class that vanishes generically on the support vanishes
(this uses §2). Hence no invariant scalar exists in that multidegree. My `s4_weights.py` (REPORT-Rrem-complete-F) shows that all seven admissible rows
satisfy the inequality.

## 4. The equivariant polynomial primitive (re-derived)

At fixed engineering and diagonal weight, the local cochain spaces are finite-dimensional rational SL(5)-modules and the differentials are equivariant.
SL(5) is reductive and we are in characteristic zero, so the Reynolds projection π onto invariants exists and commutes with d. If A is an invariant
coboundary, A = dB, then A = πA = d(πB), with πB invariant and polynomial (same weight, same finite space). Equivalently H(C)^G = H(C^G). This turns the
vanishing of the invariant class (§3) into an invariant polynomial primitive. No division by momenta occurs.

## 5. §5 exhaustiveness (re-derived, given stage 8's slot content)

On a two-metric merged term the four slots carry the following data:
- merged slot: polarization y = Z_ij x_j − Z_ji x_i, momentum U = h_i + h_j, spectator two-vector x_i∧x_j;
- packets k, m: polarizations x_k, x_m, momenta V, W, spectators x_k, x_m;
- Y: its γ part, a = e₅ with b₅∧t.

Y's three-spectator μ parts give seven spectators in total and its ν part gives four, so neither can enter a quartic that needs six (re-derived). The vector
entries are the seven positions (y, x_i, x_j, x_k twice, x_m twice) plus b₅. The covector entries are a and the momenta from {U, V, W}; Y's momentum is
−(U+V+W). The weight fixes seven momenta, so there are 8 covector and 8 vector entries, giving j = 0. By the FFT and the volume-product identity (§3), every
invariant value is a polynomial in pairings, linear in each vector position and in a. a = e₅ pairs to zero with every position in span(f₁..f₄) and to 1 with
b₅, so a ↔ b₅ is forced. The seven positions then each receive one of U, V, W.

The quartic primitive is evaluated with slot k and slot m swapped as well, because both orders arise in the binary differential. The merged spectators are
antisymmetric, and the six merged pairs all occur. So the space of all allowed values is exactly the span of the 3⁷ assignment sums I enumerated in
`s5_rank.py`. That span has rank 3, and rank 5 with T₍₂₂₎ and T₍₄₎ (REPORT-Rrem-complete-F). **Reported:** the slot content itself (which fields
and spectators the merged inclusion carries), and evenness of the external packets.

## Replay

`code/modules.py` (under 1 s, exact mod 2³¹−1, one core, nice 19). Earlier scripts as cited.
