# REPORT-C-0012: the E₀ datum is [t⁻⁵ t̄⁰]G, with G the pinned numerator *without* the volume factor t⁴ (the audit's correction). One r is pinned to the conjugate normal direction. Power-like t̄-poles are continued analytically, so there is no divergence. Every parity-allowed family measured at m ≤ 6 has t̄-order ≥ 1 at the face, so it gives no E₀ residue (one prime). The physical m = 7 channel (7,1) is not yet measured: a parity-forbidden probe has order 0, so b = 0 is likely allowed there (heuristic). Its exact datum is priced above the gate.

Track C, Claude worker, 21 Nov 2026, 07:15Z–11:20Z. Instruction: `inbox/INSTR-C-0012.md`, with the controller's supplement (two processes) and audit alert (09:35Z). Notes:
- NOTE-C-0012-1 (plan): its §2 convention is **withdrawn**, see C12.4.
- NOTE-C-0012-2 (E3 order): read it as a **probe**, see C12.2.

Labels:
- **Proved:** a complete argument.
- **Verified:** exact arithmetic mod 1048573 and 1200061.
- **One prime:** mod 1048573 only.
- Otherwise **conditional** or **heuristic**.

Setting as in REPORT-C-0011:
- contour lines λ(t) = e₀ + t e₇ and λ̄(s) = e₃₁ + s e₂₄, with s = t̄;
- generic kinematics (a random SO(11) applied to A's momenta) and fixed ε's;
- coordinate-flat [dλ̄][dr], whose chart Jacobian is s⁶ (REPORT-C-0011);
- all orders below are at the face s = 0, at fixed generic t₀.

## Verdicts (first)

**C12.4: the reading. Proved, under the premises of REPORT-C-0001 item 4; convention corrected per the audit.**
- **The formula.** REPORT-C-0001 established, under its premises ({D,H} = 1 for ξ > 0; ∫Q(Z) = 0 for Z vanishing near the apex; Stokes for E₀Ω):

  δ₀(Ω) = −∫J(Ω) = lim_{u→0} ∫|t|^{2u} QΩ = −Res_{u=0} ∫ |t|^{2u} (r·∂_λ̄ t̄ / t̄) Ω.

  The proof: integrate by parts, use Q|t|^{2u} = u|t|^{2u}(r·∂_λ̄ t̄)/t̄ (only t̄ depends on λ̄), and note that u·(a simple pole) gives the residue.
- **The computed object.** Ω is the boundary primitive. In its r-Berezin, the chain (and the descendant ε's) has **one r pinned to ℓ_n(r) = r·∂_λ̄ t̄**, the differential of the conjugate normal coordinate, together with an explicit 1/t̄.
  - Here t̄(λ̄) = B̄_{(34)}(λ̄)/λ̄₃₁². It has degree 0 and equals −2s on the conjugate line (checked).
  - C8–C11 computed the unpinned Berezin, which is neither the density nor this primitive.
- **Convention (corrected).** Let **G(t, t̄)** be the pinned coordinate numerator, **without** the holomorphic λ-volume t⁴ and **without** the pin's 1/t̄. G is exactly what every C12 script computes: Ω·F/det B. No t⁴ appears in any script.
  - The density is t⁴ G dt∧dt̄/t̄, and ∫|t|^{2u} t^{a+4} t̄^{b−1} ⋯ selects a − b = −5 from the angle. The radial factor ε^{2u+2b}/(2u+2b) has a pole at u = 0 iff b = 0.
  - **So the E₀ datum is [t⁻⁵ t̄⁰]G = [t⁻¹ t̄⁰](t⁴G)**, followed by the Gr(2,5) angular integral.
  - Unit test (the audit's): G = t⁻⁵ gives the logarithm.
  - NOTE-C-0012-1 §2 defined ĝ as the numerator "times t⁴" and then took ĝ₋₅,₀. Together these select [t⁻⁹ t̄⁰]G, the wrong jet. **That convention is withdrawn.**
  - **Re-reading:** no t-jet coefficient was extracted in C12. The only numbers are s-orders and s-leading values of G at fixed t₀, which the convention does not affect. C10's off-contour E1Θ number 176050 was [t⁻⁵](Ω/det B), already the corrected convention. It is a fixed-λ̄ value, not a contour datum, and on the contour E1Θ has b ≥ 2 (C12.1).
- **Parity of pinned channels (proved; agrees with the audit).**
  - On the contour the 23 r's are k ε-rows, the pin, m operator slots and q_θ regulator rows (r θ). So q_θ = 22 − m − k.
  - The θ-chain survives only for **k even**. The allowed (m, q_θ, k) are (4,0,18), (5,1,16), (6,0,16), (7,1,14), (8,0,14), ….
  - **So the physical m = 7 channel is (7,1), E3Θ and its siblings, at k = 14.** The arrangement (7,0) at k = 15 vanishes physically.
  - My E1 run ((5,0), k = 17) and E3 run ((7,0), k = 15) have no Θ row. A generic functional stands in for the θ-factor, so they are nonzero **order probes of channels that vanish physically**. The plan said m = 7 enters as (7,1), but the E3 run probed the k = 15 arrangement; the audit caught this.
- **Correction to REPORT-C-0011.** Terms with b < 0 are power-like. E₀'s analytic regulator continues them without a residue, so **they neither contribute nor make E₀ ill-defined.** The "b < 0 ⇒ divergence" criterion belongs to a cutoff scheme (E_c), not to E₀. At every m, only the single coefficient [t⁻⁵ t̄⁰]G matters.
- **Conditional:**
  - REPORT-C-0001's premises;
  - the choice of normal coordinate (a regular unit factor on the datum);
  - the angular and fibre normalization (A0016);
  - the comparison of E₀ with CK's smearing prescription, which needs a separate argument (the audit; track E).

**C12.1: no E₀ residue from the parity-allowed families at m ≤ 6 that were measured (one prime).**
- Pinned flat s-orders by rational reconstruction (22 s-points; 27 for E3). The coordinate order is the flat order + 6.

  | family | (m, q_θ, k) | channel | flat order | coordinate order | t₀ |
  |---|---|---|---|---|---|
  | m = 4 skeleton | (4,0,18) | allowed | −3 | **3** | 5, 7 |
  | **E1Θ, physical** (actual Θ row and θ-integrals), vertex 1 | (5,1,16) | allowed | −4 | **2** | 5, 7 |
  | E1Θ, vertices 0, 2, 3, 4 | (5,1,16) | allowed | −4 each | **2** | 5 |
  | surplus defect families S1, S2, S3 (generic defect rows) | (5,1,16) | allowed | S1 −4, S2 −4, S3 −4 | **2** | S1: 5, 7; S2, S3: 5 |
  | E2, vertex pairs (1,3) and (2,4) (generic functional) | (6,0,16) | allowed | −5 | **1** | (1,3): 5, 7; (2,4): 5 |
  | E1 probe, vertices 0–4 | (5,0,17) | vanishes | −4 | 2 | 5 (vertex 1: 5, 7) |
  | E3 probe, vertices (1,2,3) | (7,0,15) | vanishes | −6 | 0 | 5, 7 |

- **Generic stand-ins are lower bounds.**
  - In E2 the rank-one functional replaces the θ-factor's bilinear form in the two external D-vectors, with one functional shared by all patterns. The physical E1Θ construction is built the same way (one θ-vector per vertex, shared by the patterns); for E2 this is assumed, since its physical θ-factor has not been built.
  - In S1–S3 generic rows replace the defect rows w(k,K,o), which are λ̄-independent.
  - The value is multilinear in these objects. So the physical family has order **≥** the measured one (for E2, under that assumption).
  - E1Θ uses no stand-in.
- *(one prime)* **The orders are orders of a double Laurent series.**
  - The fixed-t₀ s-order equals the order b of Σ g_{ab} tᵃ t̄^b only if no denominator mixes t and t̄. A factor 1/(t − c t̄) would make the density non-Laurent at the apex, and would put a root of the reduced s-denominator D(s) at s = t₀/c.
  - D(s) was found identical at t₀ = 5 and 7 for m4, E1 probe, E2 (1,3), S1, E1Θ (vertex 1) and the E3 probe.
- **Conclusion.** For m4, E1Θ (all five external vertices), S1–S3 and E2, the coordinate t̄-order is ≥ 1, so b = 0 is excluded and there is **no contribution to δ₀**. This covers the measured part of Ω∘Q¹⁷ (the pinned k = 16 channel: (5,1) and (6,0)). The count is vertex-independent wherever tested.
- **Still open for Q¹⁷:**
  - E2 at the other 8 vertex pairs (expected by vertex independence; heuristic);
  - the (6,0) N/ω-free families with defects (E1 + one defect, two defects), not built;
  - the 710 N/ω patterns of (6,0), which need N-actions and ω-propagators.

  Every measured family obeys flat order −(m − 1), with or without Θ slot and defect. This supports the same for the unbuilt families *(heuristic)*.

**C12.2: m = 7. The count allows b = 0 (heuristic). The datum is priced above the gate.**
- **Probe.** E3 is the m = 4 skeleton with external R₁ at vertices 1, 2, 3, contracted with a generic rank-one functional, in the (7,0), k = 15 arrangement.
  - Flat −6, so **coordinate order 0**. Degree 9/9 rational function, 27 s-points for 19 unknowns; s = 21 was recomputed in a second run and came out equal. At t₀ = 7 the order is also −6 (degree 9/9), and D(s) is identical at t₀ = 5 and 7.
  - The pattern m = 4, 5, 6, 7 → −3, −4, −5, −6 holds.
- **Physical channel (7,1), not measured.** By the parity rule the E3 probe itself vanishes physically. The parity-allowed version has the Θ row as an eighth slot, 14 ε rows and the pin.
  - At m = 5 the probe without Θ (E1, −4) and the physical family with Θ (E1Θ, −4; also S1, S2) agree. So the (7,1) family is expected at coordinate order 0 *(heuristic)*: **b = 0, and with it a nonzero datum, is allowed by the count but not shown.**
- **Pricing.**
  - (a) **Order count of the physical (7,1) structure.** E3Θ with the Θ slot (8 slots, the sum over the Θ position) and a generic stand-in for the trilinear θ-integral: about 8 × 142 s ≈ 19 min per s-point, so ≈ 9 h for 27 points on one core (≈ 4.5 h on two). **Within the gate**, but outside this instruction's time; proposed as C13.1.
  - (b) **The datum [t⁻⁵ t̄⁰]G of the complete E3Θ family.** This needs all 10 vertex triples and the actual θ-integral, ≥ 3 h per (t, s) point, and the t-expansion of the s⁰ coefficient (≈ 27 s-points at each of ≈ 25 t-points). **≈ 2000 CPU-h by brute force, far above the gate.**
  - Proposed reduction for (b):
    - one determinant over the Grassmann algebra Λ(ρ₁…ρ₈) in place of the 8! signed assignments (as in C0007_ralg), with cofactors for the external contractions; gain not measured (estimate 10–10³);
    - truncated Laurent arithmetic in (t, s) up to the order (−5, 0) in place of rational reconstruction, which cuts ≈ 700 points to a few.

**C12.3 (m = 8):** in E₀ there is no divergence question (C12.4). The physical m = 8 channel is (8,0) at k = 14. It enters δ₀ only through its own [t⁻⁵ t̄⁰]G; the count suggests coordinate order −1 there, so b = 0 is allowed. Not run.

**C12.5 (A0016-3 cross-check):** not run (optional).

**For tracks D and E:** nothing here bears on the b-ghost measure. The E₀ reading uses REPORT-C-0001's premises; whether E₀ agrees with CK's smearing is the open comparison the audit flagged (track E).

## Next-instruction draft (INSTR-C-0013)
> **C13.1 (the decisive order count, ≈ 5–9 h, two processes).** The physical (7,1) structure on the pinned contour.
> - Build E3Θ: 14 ε, the pin, 7 operator slots, and the Θ row as eighth slot summed over its position, with a generic stand-in for the trilinear θ-integral, sharing one stand-in across patterns as the physical θ-factor does (so the result is a lower bound).
> - Validate the Θ-slot construction at m = 5 against the physical E1Θ values of C12.
> - Measure the s-order at t₀ = 5, 7 and the double-Laurent check.
> - If the coordinate order is ≥ 1, b = 0 is excluded at m = 7: post a NOTE at once and go to (8,0). If it is 0, go to C13.2.
>
> **C13.2 (engine, ≈ 3–4 h).** The Grassmann-determinant form of the signed assignment sums, plus truncated Laurent arithmetic in (t, s) to the order (−5, 0). Validate on m4, E1Θ, E2, S1 and E3; report the measured speed-up and the projected cost of C13.3 before running it.
>
> **C13.3 (the first E₀ datum, gate 1 CPU-day).** [t⁻⁵ t̄⁰]G (G without t⁴) for the complete (7,1) family E3Θ at one prime and one fibre point, with the exact4 control.
> - A nonzero value with a non-vacuous vanishing control: post a NOTE at once.
> - Scope statement: one family, one fibre point, not the angular-integrated residue.
>
> **C13.4 (Q¹⁷ closure).** E2 at the remaining vertex pairs; the (6,0) families with defects; N/ω counting.

## Reproduction and hashes
Run from `two-loop-C/work/`. Modules: C0002–C0011 in `work/`. The second prime is set with `P20=1200061`.

| command | output | runtime |
|---|---|---|
| `PIN=1 A6=0,1,2,3,4,5 OUTSUF=-pinned python C0012_sorders.py` | `C0011-sorders-pinned.json`: pinned orders for m4, E1 probe (vertex 1), E2 (1,3) at t₀ = 5, 7 | 22 min |
| `FAMS=S1 python C0012_defect_sorders.py` | `C0012-defect-sorders-S1.json` | 6 min |
| `SECTORS=m4,E1,E2,S1 python C0012_denoms.py` | `C0012-denoms.json`: the same orders plus the reduced s-denominators at t₀ = 5, 7 (double-Laurent check) | 28 min |
| `SECTORS=E1 T0S=5 EJX=j OUTSUF=-E1vj …` (j = 0, 2, 3, 4); `SECTORS=E2 T0S=5 EPAIR=2,4 OUTSUF=-E2p24 …`; `SECTORS=S2` (and `S3`) `T0S=5 OUTSUF=-S2 …` | `C0012-denoms-E1v*.json`, `-E2p24.json`, `-S2.json`, `-S3.json` | 2–25 min each |
| `JXS=1 T0S=5,7 OUTSUF=-jx1 python C0012_e1theta_sorders.py`; `JXS=0,2 T0S=5 OUTSUF=-jx02 …`; `JXS=3,4 T0S=5 OUTSUF=-jx34 …` | `C0012-e1theta-sorders-jx1.json`, `-jx02.json`, `-jx34.json`: physical E1Θ | 23 min each |
| `T0S=5 python C0012_e3orders.py` | `C0012-e3orders.json`: E3 probe, s = 1…27 | 64 min |
| (as run) `python C0012_e3merge.py C0012-e3orders-runA.log C0012-e3orders-ext.json` | the same JSON from two runs, s = 1…21 and s = 21…27 (`SSTART=21 OUTSUF=-ext`), with the overlap checked equal | — |
| `T0S=7 OUTSUF=-t7 python C0012_e3orders.py` | `C0012-e3orders-t7.json` | 69 min |
| `SECTORS=E3 python C0012_denoms.py 0 C0012-e3orders.json C0012-e3orders-t7.json` (with `OUTSUF=-E3`) | `C0012-denoms-E3.json` | seconds |

`C0012_sorders.py` is C0011_sorders.py plus `PIN`/`tbar_grad` and `EJX`/`EPAIR` (the defaults reproduce C0011). `C0012_e2orders.py` is C0010_e2orders.py with any number of slots. The C10/C11 files in `work/` are unchanged.

Hashes (SHA-256) are in `work/C0012-manifest.json` (27 files: the 25 work files and NOTE-C-0012-1, -2; the manifest's own SHA-256 is 2754b32dd54f31ef8444ed12158cd5ae1af3111b2f50bfc42902e3d96b1ac329). They were checked on the device.
