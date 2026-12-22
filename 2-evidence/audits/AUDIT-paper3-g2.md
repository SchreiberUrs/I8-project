> Editorial note (release of 22 Nov 2026): copy of the audit report `work/audit-paper3-g2/AUDIT-paper3-g2.md` from the project workspace; the same file is at `two-loop/phase3/work/audit-paper3-g2/AUDIT-paper3-g2.md`. Paths in the report are relative to the workspace, which `two-loop/phase3/` mirrors; paths beginning with `I8/` refer to the release. Absolute local paths and passages about private correspondence are replaced by relative paths or bracketed markers (see `two-loop/phase3/README.md`). The report text is otherwise unchanged. The auditor was a single AI agent; no human expert has reviewed the report.

# Independent audit of paper 3, group G2: lowest valence and the seven-field results

Auditor: a fresh Claude agent, not involved in tracks A or B, in the strategy audit or in the paper-3 draft. Brief: `BRIEF-audit-paper3-g2.md` (19 Nov 2026). Work period: 19 Nov 2026, 16:25–17:40 UTC. I wrote only in `I8-workspace/work/audit-paper3-g2/`. The draft was first audited as snapshotted at 16:27 UTC (`snapshot/paper3-src/`). The writer had edited it in the meantime, so it was re-snapshotted at 17:01 UTC (`snapshot/paper3-src-1701Z/`, hashes in `snapshot/paper3-src-1701Z.sha256`; `sec-seven.tex` is `82136cdb…b567`). The 17:01Z edits already narrowed two of my G2.3 points: the upper bound is now stated "under the archive's stationary/physical comparison and Gram-extension premises", and the improved bounds are now "put on hold" rather than "withdrawn". **The "old text" strings in §6 refer to the 17:01Z version.** If the writer has edited the draft again, check them against the current files.

## 1. Release impact (read first)

**I found no error in any released claim.**

One unresolved internal inconsistency concerns objects that also appear in the release. Track B's NOTE-B-0005-9 found that two rank counts on the same 2231-dimensional leading angular-two target add up to more than the target's dimension:

- 1451 independent necessary rotation equations,
- plus 783 independent contact-image corrections,
- gives 2234 > 2231.

The released CHI9/CHI9-SEVEN sizing bounds use the same target (184+941+1106 = 2231, plus 2+1 higher jets = 2234) and a 761-dimensional subset of the same contact image (340+418+3). Those bounds are at most 2,234 coordinates, at least 762 attainable directions and at most 1,472 conditions. They appear in `I8/2-evidence/CLAIMS.yaml`, item `open-chi9`.

Track B never located the cause. It asserted, without a demonstration, that the bound 1472 is independent of the problem. My own bookkeeping (`out/g2_small_checks.txt`) shows the following:

- The overflow arises only when the two most recent unreleased additions are combined:
  - the 15 rotation equations from labels 422/440 (1436 → 1451);
  - the four "four-bridge" hook columns (779 → 783).
- Every combination that includes the released 761 is consistent: 1451 + 761 = 2212.

The released numbers are therefore probably safe, but this is not proved. If the cause turns out to be an undercount of the 2231 target, or non-genuine columns inside the released 761, the released 1,472 would change. I recommend resolving NOTE-9 before paper 3 is released (decisive check in §4.3). This is a *risk* flag, not a finding of error.

## 2. Verdicts

| Item | Verdict | Summary |
|---|---|---|
| **G2.1** Finite-jet lemma \(\pi_{11}[O]\neq0\) | **(a) verified** | The filtered tree-transfer argument (A2) is correct. Every identity used by the released ten-wave contradiction has at most 11 slots, and transfer cannot lower valence. The lemma is also a one-line corollary of the audited nine-plane detector (strategy audit P2). Exclusion of cancellation by \(\pi_{11}[\widehat{\mathcal A}_2]=0\) needs no assumption about \(\chi_9\). |
| **G2.2** No candidate anomaly at 4, 5, 6 fields | **(c) gap** (no error found) | **Four fields:** verified. **Five fields:** verified; I independently recomputed the \(S_5\) Molien counts \(1,0,1,1,2,2,5\), the target \(5-1=4\), the Spin(7)-invariants of \(\Lambda^\bullet 8\) (degrees 0, 4, 8) and the dominant flag degrees. **Six fields:** I replayed B's certificate on Linux with archive modules extracted from a workspace zip. It reproduces the fibre ranks 30/23/30, the compatibility ranks 31/45/46 on 225 columns and the spherical counts 96, 97, 115, 25, 14, so the upper bound 83 is reproduced. **The decisive opposite bound is not replayable:** the 83-square image minor and the first-jet value 293 read two numeric matrices that exist nowhere in the workspace. The result also rests on three premises that paper 3 does not state: the free stationary comparison of CHI9 §4.1 (released only as "derived"), the tree/BV elimination of CHI9 §4.2, and the release's one-particle normalization. It holds only in the supersymmetry-ghost-leading read. |
| **G2.3** Seven-field rigid group | **(c) gap** | **Lower bound \(\dim\ge5\) and \(\dim L_7\ge5\):** verified (rank 5 over \(\mathbb Q\), recomputed). It needs the stationary transfer (P7) and the premise that all ten reads are local-cohomology functionals; I did not recheck that premise. **Upper bound 1472:** rests on a single-agent single-Gram argument whose archived steps I could only partly replay, and on the 2231/761 counts that NOTE-9 calls into question. **The NOTE-9 inconsistency was never resolved.** The 17:01Z draft says correctly that the improved bounds were "put on hold", but it does not say the inconsistency is unresolved or that it concerns the inputs of 1472. |
| **G2.4** Blind charts | **(b) verified with corrections** | I checked all three proof inputs:<br>• the full-BV to one-pole reduction;<br>• the fixed Cartan-pure slice: an independent exact Clifford computation gives dim \(R=8\), vanishing vector bilinear, two-form bilinear \(=f\cdot(p_1\wedge p_2)\) with \(f\) of rank 8, and annihilator dimension 5 at a pure point;<br>• the cut-symbol normalization.<br>My own character code gives the 41 and 877 section counts, and the Casimir scan has its unique zero at \((2,2,1,1)\). A **third, independent merger implementation** of mine also gives injectivity on the 41-dimensional space: my own random section generators saturate at rank exactly 41, and on them the 41×41 merger determinant is \(9148\bmod10007\). A8's independent merger replays bit-for-bit (minors 443 and 283 mod 1013), and B's certificate (det 778 mod 1009) replays as well. Corrections: the support statement needs a gluing qualifier; the dependence on lower restoration through six fields should be stated; the soft-line Tate ranks were replayed by A9 from B's own script, not recomputed independently. |
| **G2.5** Common lower fill; open completeness | **(b) verified with corrections** | **Root-level replay of one complete rational read:** the archived evaluator, run on a different platform (Linux, Python 3.10), regenerated the 3330 read. That covers all 54 rational contacts with their orbits, all 540 inner partitions, the oriented wall magnitude 36 and the incidence −1 on 18 fixtures, all identical to the receipts. My own pure-Python code then re-assembled all ten rows from the receipts and reproduces the full \(10\times9\) matrix exactly. Confirmed: ranks 4/4 and 5/5, \(v_*\), \(v_{**}=v_*+h_0/189\), \(F\), \(F(GX-Dv_*)=-4096/21\), \(F(Dh_0)=-36864\), the minor \(2877175684489700966400\) and \(189^{-1}\equiv12830\). **Overstatement:** the nine reads are only eight independent functionals and impose just **four** independent conditions on \(GX\). The tenth read imposes **none**: \(Dh_0\) vanishes on the nine minimal reads, so membership on \(F\) is automatic once \(F(Dh_0)\neq0\). Completeness is open, as stated. |

## 3. What I did independently

All exact arithmetic is in pure Python (`fractions`) or SymPy. Inputs are byte copies with SHA-256 hashes (§8).

0. **Regenerated one complete rational read, 3330, at root level** with the archived evaluator on a different platform; details in item 5.
1. **Re-assembled all ten seven-field reads from the archived rational receipts** (`scripts/g25_assemble.py`). I used none of the tracks' or the strategy audit's code. The definitions of the reads are taken from the reports: the angular Taylor degree per mark, and the four 3210 flag invariants, whose formula follows A10's `flags()`. For each read:
   - summed the attachments, contacts and inner partitions;
   - solved the angular Vandermonde systems exactly;
   - added the documented outer walls (3330: −36; 3210: \(4284\,I_4\); 3321: B6 wall; \(F\): +4096);
   - recovered the 3210 coefficients from the four-flag system (det \(-2796970176000\)).

   The nine rows equal `A0011-nine.json` exactly. The higher read equals the strategy-audit \(F\) over \(\mathbb Q\) and reduces to A11's modular row. Its three degree-four angular remainders vanish exactly, which is a consistency check, since five sample angles are used where four suffice.
2. **Exact linear algebra on the matrix** (`scripts/g25_linear.py`): ranks, fills, minors, left kernels and the genuine-condition count (§4.5).
3. **Characters and representations:**
   - \(S_5\) Molien series (`molien_s5.py`);
   - \(S_7\)/\(S_8\) Schur-functor characters of the standard representations, giving 41 and 877 and the GL\(_7\) dimension 35,135,100 (`g24_sections.py`);
   - Spin(7)-invariants in \(\Lambda^d S\) via octonionic Cl(7) (`g22_spin7_invariants.py`);
   - an exhaustive scan of the Casimir zero-eigenvalue formulas of NOTE-B-0004-4 and NOTE-B-0005-10 (`g24_eigen_scan.py`).
4. **Cartan-pure slice** (`g24_pure_slice.py`): an exact 32×32 complex Clifford computation over \(\mathbb Q(i)\). **Merger:** a third implementation (`g24_merger_indep.py`) with its own section generators, flags and prime.
5. **Replays of others' code, in a VM-local sandbox copy (never in the originals).** `scripts/sandbox/setup_sandbox.sh` rebuilds the sandbox.

   *Setup.* Most loop replays import modules from a private agent archive through hard-coded Windows paths (§5.1). I found those modules inside the workspace zip `I8-workspace/I8-all-order-handoff-20261110.zip`, under `research/work`; 36 of the 38 archive inputs recorded in `B4-certificate.json` are hash-identical there. I extracted them into the sandbox and linked the expected path to them. Two sandbox-only patches were needed:
   - a pure-NumPy fallback when the Windows DLL `A0010_jetllvm.dll` cannot load. This is the code path the native kernel was verified against in `A0010_native.verify`.
   - one path constant in `B4_six_spherical.py`.

   Their diffs are in `scripts/sandbox/`.

   *Results.*
   - **3330, root level** (`scripts/sandbox/cold3330.py`, mirroring `A0010_Q3330.cold()`): all 54 rational contact attachments with their rational orbits and all 540 inner partitions regenerated; every one equals the archived receipt (`out/cold3330_regenerated.json`). `A0010_topwall.py` (magnitude 36) and `A0010_absolute.py` (incidence −1 on 18 fixtures) regenerate their receipts, and `A0010_Q3330.py` reassembles \((0,-1512,0,\dots\mid-36)\).
   - `A0011_nine.py` and `A0011_ten.py` reproduce `A0011-nine.json` and `A0011-ten.json` byte-for-byte in content.
   - **B4, partial** (`scripts/sandbox/replay_b4_partial.py`) reproduces the four-field gluing (79/79), all five-field data, the six-field fibre ranks 30/23/30, the compatibility ranks 31/45/46 on 225 columns, the spherical counts 96, 97, 115, 25, 14, and the seven-field stalk table.
   - `B5_merge_certificate.py` gives det 778 mod 1009.
   - `B5_soft_longitudinal.py` gives the Tate dimensions and ranks (40,184,410; 34,149), (40,188,436; 34,153) and (40,192,462; 34,157).
   - `B5_pure_cut_control.py` (496 rational pairs) passes.
   - A8's independent merger `A0008_merge.py` gives an identical 41×41 matrix, minors 443 and 283 mod 1013, and the same exact first entry \(-97911914430200338543132143703260795187584\).
   - The strategy audit's `audit_higher_fill.py` gives identical \(F\), minor, shift and \(v_{**}\).
   - `verify_higher_row.py` gives the residues 28900, 15409, 12830.
6. **Not replayable from the workspace.**
   - The six-field 83-square image minor and the first-jet value 293 of B4 need `five-complete-matrix-1009-0-210.npy` and `five-angular-fibre-1009.npz`. Neither is in any workspace zip.
   - `B5_overlap_replay.py` needs further nested archive modules (e.g. `internal-m4-genuine-q7-final/…`) reached through other hard-coded paths. I stopped there.
   - The 3210/3111/3321 root evaluators load the Windows-only `B6_orbit_native.dll`.

## 4. Findings

### 4.1 G2.1 — finite-jet lemma (paper §4.2, REPORT-A-0002)

*Claim.* In the released local, fixed-free-data BV category, \(\pi_{11}[O]\neq0\): no local ghost-zero \(B\) makes \(O+sB\) vanish through total BV valence 11. Hence \(\pi_{11}[\widehat{\mathcal A}_2]=0\) would exclude cancellation for either value of \(\chi_9\).

*Check.*

1. **The reductio is set up correctly.** If \(\pi_{11}[O]=0\), take \(E=O+s_0B\in F^{12}\). Then \(S_0+\beta S_1+\beta^2S_2+\beta^3B\) has defect exactly \(\beta^3E\) through order three, because the lower defects vanish. \(s_0F^q\subset F^q\) holds because \(S_0\) starts at valence two.
2. **Tree transfer preserves the lower valence bound.** A tree with marked valence \(v_E\) and classical vertices of valence \(\ge3\) has \(v_E+\sum_j(v_j-2)\ge v_E\) external slots. A two-valent insertion preserves valence, and there are no tadpoles or loops. So every coefficient with at most 11 external slots of \(\tfrac12(W,W)\) vanishes. I also checked the bracket bookkeeping: the 11-slot Ward coefficient pairs \(W\)-components of valence at most 12 through one contraction. The transferred defect at 11 slots is therefore exactly what the order-three tree theorem uses.
3. **The arity audit against the released proof** (`I8/1-papers/src/order-three/main.tex`, §"How the ten-leg test works"; `component.tex`) holds. The proof uses:
   - the five- and seven-wave lower tensors;
   - nine-wave trees, their soft limits and their Ward and gauge identities (10 slots);
   - the eight-wave calibration;
   - the ten-wave residue with one ghost (11 slots).

   No ghost-two or higher-arity identity is used. A search of the released source for twelve-slot or two-ghost identities found none.
4. **Independent corollary route.** If \(\pi_{11}[O]=0\) then \(r_9\pi_{11}O=-r_9\pi_{11}sB\in\operatorname{im}M\). This contradicts Theorem 4.x (`thm:detector`), which is audited (P2, verdict (a)). The two routes share the same window argument, so this is not circular.
5. **The exclusion statement follows by linearity of \(\pi_{11}\).** If \([\widehat{\mathcal A}_2]=-b^3[O]\) with \(b\ne0\), then \(\pi_{11}[\widehat{\mathcal A}_2]=-b^3\pi_{11}[O]\ne0\). No \(\chi_9\) input is needed.

*Wording.* The lemma, its sketch and the table entry are accurate. The status can be upgraded (correction C1).

### 4.2 G2.2 — no candidate anomaly at 4, 5, 6 fields (§6.1, REPORT-B-0004, NOTES B-0004-1…4)

*What is actually proved.* B4 computes the free (associated-graded) invariant stationary group \(H^1_Q(M_n;20)\) for \(n=4,5,6\) and finds it zero. It then argues by successive subtraction in the "SUSY-leading read" that a closed leading Ward violation at those arities can be removed whatever lower primitives were chosen.

B4 states the limits explicitly: *"The free isomorphism alone gives no identification of an arbitrary finite total-BV jet, additional bosonic gauge/observation sectors, or the full interacting quotient defining \(\chi_9\) … this report does not infer \(\pi_7\) equality for every component of an unrestricted BV cochain."*

*Premises,* named in B4 and NOTE-B-0005-13 as "classical relative-BV, physical-tree and free one-particle":

- (i) the free stationary comparison \(H^{12}_{\rm free,stat}(n,9)\simeq H^1_Q(M_n;20)\) for \(n\ge4\) (CHI9 §4.1, eq. (8)). The release lists it only as part of the evidence for the *derived*, unaudited claim T2.
- (ii) tree BV elimination and the bare/dressed curvature distinction (CHI9 §4.2).
- (iii) the release's flat-vacuum, kinetic and asymptotic one-particle normalization (Gate A §G2; order-three standing assumptions).

CHI9 §4.3 itself lists the filtered comparison still needed to turn free Ward vanishing into statements about the actual class. B4 avoids that need only by restricting to the SUSY-leading read. Paper 3's Proposition 6.1 states "in the supersymmetry-leading sector" but names none of (i)–(iii).

*Four fields.* The two-chart Čech argument is elementary. A Laurent monomial \(s^it^{6-i}\) always has one nonnegative exponent, so the invariant Čech \(H^1\) of a degree-six homogeneous piece vanishes. The extension across \(\{s=t=0\}\) (codimension two) uses the released depth estimates. **Verified** modulo (i)–(iii).

*Five fields.*

- Spin(7)-scalars in \(\Lambda^d 8_s\) occur exactly at \(d=0,4,8\), once each (`out/g22_spin7_invariants.txt`).
- The flag multidegrees \((L_0+d-8,T_0-d)\) with \(L_0=9+d/4\), \(T_0=11-d/4\) are \((1,11),(6,6),(11,1)\). All are dominant, so Borel–Weil–Bott gives \(H^1=0\).
- At the Gram divisor, the target is "\(S_5\)-symmetric degree-6 mass polynomials modulo \(\det G_4\)". The independent Molien series gives \(1,0,1,1,2,2,5,4,8,\dots\), so the target is \(5-1=4\). This uses that \(\det G_4\) is \(S_5\)-invariant and that \(\det G_4=0\) is the rank-\(\le3\) Gram locus.
- The adjustment rank 4 rests on the nonzero Cayley projection −9 and on multiplication by Gram lifts. The latter is a structural argument; I found no gap in it.

**Verified in outline** modulo (i)–(iii).

*Six fields.*

- The counting chain is internally consistent: \(96+115+14=225\) even columns, \(225-96=129\), \(129-46=83\).
- **Upper side (replayed).** In the sandbox, B's own code reproduces on Linux the compatibility ranks 31/45/46 on the 225 even columns, the fibre ranks 30/23/30 and the spherical counts. It uses `four-flag-trace-certificate.json` and the other archive modules, extracted hash-identical from the workspace zip.
- **Lower side (not replayable).** The image rank 83 and the first-jet value 293 read `five-complete-matrix-1009-0-210.npy` and `five-angular-fibre-1009.npz`. These are listed with hashes in `B4-certificate.json` but are absent from the workspace and all three workspace zips. The equality "\(\le83\) and \(\ge83\)" therefore cannot currently be replayed from project files.
- **Unchecked premises.** That the 46 compatibility rows are *valid* necessary equations rests on the local-primitive comparison argument. The primitive's existence on the five-plane cites the 8 Nov "IG(4,12) Bott/five-block Koszul" records (`I8-order3-20261108-011157Z-five-plane-extension.md`, etc.), which are not in the workspace or the release.
- I found nothing wrong. The step is **not fully verified**, not refuted.

*Consequence for paper 3.* "First possible lower-point detector at seven fields" is correct as a statement about reads with one supersymmetry ghost, under (i)–(iii). It says nothing about components with bosonic ghosts or antifields. The same restriction applies to "the first physical read of \([O]\) lies between seven and ten physical fields".

The paper should state the premises and the six-field status (corrections C2, C3).

### 4.3 G2.3 — seven-field rigid group (§6.2, REPORT-B-0005/-0006, NOTES B-0005-1…16)

*Lower bound \(5\le\dim H^1_{\rm rigid}(7)\), \(\dim L_7\ge5\).*

- The ten reads evaluated on the eight sextic transports \((Dh_i)_7\) have rank exactly 5 over \(\mathbb Q\) (recomputed).
- The transports are rigid cocycles: \(D^2=0\), with lower restoration through six fields.
- The reads are presented as local-cohomology duals: B6 states "All three functionals kill regular \(D_0\) boundaries", A10 gives the \(w(h)\) recurrence for 3330 (whose identity I checked), and B7 serializes the longitudinal duals for \(F\). I did not independently verify that every read kills all regular rigid boundaries. This premise is needed for the bound, beyond the stationary-transfer qualification already recorded by P7.

**Verified with this qualification.**

*Single-Gram reduction (NOTE-B-0005-4).* The logical skeleton is sound. Write \(M\) for the coefficient module and \(K_{32}=H^0(M)_{32}\) for its weight-32 kernel. Then:

- a fixed six-plane primitive;
- covariant transport, with forbidden jets only at the Gram divisor \(\Delta=0\);
- the 403 high-angular contacts and one volume-squared adjustment, giving \(QA_{32}=\Delta Z\);
- the long exact sequence for \(\times\Delta\) on the generated module (\(\Delta\) a nonzerodivisor, as in CHI9-SEVEN's `TORSION-CHECK.md`), which identifies \(H^1_{20}=\ker\Delta\) with \(\operatorname{coker}(K_{32}\to H^0(M/\Delta M)_{32})\).

The bound \(\dim H^1\le(\text{forbidden coordinates})-(\text{genuine corrections})=2231-761+2=1472\) is valid *provided* the 2231 is an upper bound on the true target and the 761 columns are genuine contact images in that target. Several steps rest on archived 8–9 Nov computations (incidence diagonals for labels 2, 211, 22, 222; the rank-three scalar window; the 16:35 contact comparison) that are not in the workspace. The new label-(1,1) incidence count is consistent (1273+213 = 599+665+222 = 1486). In the sandbox, `B5_sixplane_11_sizes.py` reproduces the dimensions (1273, 213; 222; 599), and `B5_sixplane_replay.py` restores the terminal rank 222. The middle rank 665 did not finish within the VM's 45-second call limit and has no checkpoint, so it was not replayed. The released CHI9-SEVEN phrases the same number as holding "under the archived extension hypotheses"; B's handoff later calls it "unconditional". The paper should keep the qualifier.

*The NOTE-9 inconsistency and its "resolution".* There is no resolution in the outbox, the handoffs or the steering log; B kept NOTES 6–8 "on hold". The rank sums (`out/g2_small_checks.txt`) are:

| Rotation equations | + 761 (released) | + 779 (NOTE 7) | + 783 (NOTE 8) |
|---|---:|---:|---:|
| 1436 (NOTE 8) | 2197 | 2215 | 2219 |
| 1451 (NOTE 9, with 422/440) | 2212 | 2230 | **2234 > 2231** |

Valid necessary equations \(R\) annihilate every genuine correction column \(C\). That is because corrections are obstruction values of exact, hence closed, cochains. So \(\operatorname{rank}R+\operatorname{rank}C\le\dim T\), and the overflow by three implies at least one of:

- (a) at least three invalid rotation rows (e.g. the 15 new 422/440 rows);
- (b) at least three non-genuine or misnormalized correction columns (e.g. the four new bridge columns);
- (c) \(\dim T>2231\).

Only (c), or an error inside the released 761 masked by slack in earlier sums, would affect 1472. The decisive check is to evaluate all 1451 rotation rows on all 783 correction columns at common flags and in a common normalization. The product must vanish identically; any nonzero block localizes the error. B's 18:03 handoff confirms that the partial checks done (split versus raw 14-column polynomials, hook PBW cancellation) "do not validate the full sum". The bounds 756, 102, 33 and 13 all combine rotation equations with contact ranks and must not be used. NOTE-5's 756 was not explicitly held by NOTE-9, but it belongs to "the combined four-span rank subtraction in that route" that REPORT-B-0005 put on hold.

*Paper wording.*

- The 16:27Z draft said the improved bounds "were withdrawn". The 17:01Z draft says "put on hold … (2234 against 2231), and was not used in its final report", which is accurate. It still omits two facts: the cause is unknown, and the same 2231-dimensional target and part of the same contact image enter the bound 1472.
- The "one-dimensional" expectation in the same remark is sourced. TWO-LOOP-STRATEGY, "Refuted as decision criteria", lists "one-dimensional seven-wave rigid cohomology under the stated stationary return". A second refuted expectation is worth recording beside it (INSTR-B-0005, B5.3): that the seven-field class of \([O]\) would be independent of the lower-order choices because the groups at four to six fields vanish. B5 and A10 refuted it, since \(h_1\) moves 3330 by −1512.
- Prop. 6.2's status paragraph presents 1472 without the NOTE-9 caveat.

(Corrections C4–C6.)

**Verdict: (c) gap.**

### 4.4 G2.4 — blind charts (§6.3; NOTE-B-0005-13 with 10–12, REPORT-A-0008, NOTE-B-0005-17, A9)

*Logic.* For a Wess–Zumino-consistent breaking with lower components restored through six fields, the eight-field ghost-two equation \(D_0Z_8+D_1Z_7=0\) says \(D_1Z_7\) vanishes in local ghost-two cohomology on the nonsoft rank-two chart. If \(D_1\), restricted to the 41-dimensional section space, equals a nonzero multiple of the alternating pair-merger, and the merger is injective, then the 41 coordinates of \(Z_7\) vanish. The argument is sound given its three inputs, which I checked separately.

1. **Full-BV to one-pole reduction.**
   - Unit pairs (gauge, reducibility, KT, light-cone auxiliaries) split regularly on and off the cut. Eliminating them perturbatively in \(c\) creates only regular kernels.
   - At one common ghost the only physical pole of the eight-field marked tree is the classical cubic sewn to \(Z_7\): a marked term with a retained physical antifield needs two ghosts, and a ghost-corrected cubic cannot multiply a zero-ghost residue.
   - A8's qualification is needed. Closing the connected tree uses the external one-particle normalization, which excludes a marked unary characteristic \(K_\phi c^2L\phi'\) by its weight (19 momentum powers against at most 5 boost units).
   - For the two-loop breaking, "matched lower amplitudes" means the lower restoration through six fields, which is the subject of G2.2. **Verified in outline.**
2. **Fixed Cartan-pure slice.** My independent computation (`out/g24_pure_slice.txt`) gives:
   - \(C\Gamma^{(k)}\) symmetric for \(k=1,2,5\);
   - for a totally null plane \(P=\langle e_1+ie_2,e_3+ie_4\rangle\), \(R=\ker\slashed p_1\cap\ker\slashed p_2\) has dimension 8;
   - all 11 vector bilinears vanish identically on \(R\);
   - all 55 two-form bilinears equal \(f(c)\,(p_1\wedge p_2)^{\mu\nu}\) with \(f=-2x_0x_7+2x_1x_6-2x_2x_5+2x_3x_4\) of rank 8;
   - at a pure point \(f(c)=0\) the spacetime annihilator has dimension 5.

   So \(f=0\) with the translation ghost set to zero is a consistent CE slice. Faithfulness on the 45-dimensional target is the projective statement checked by A8; a single spinor does not suffice. **Verified** (algebraic part independently).
3. **Cut symbol and 41-dimensional injectivity.**
   - The cubic scalar \(\propto[ij]^2\) times the mass derivative \(2[ij]x(k)\) gives a common multiplier \(\propto[ij]\), with relative signs \((-1)^{i+j}\) from the fusion kernel \(e_i-e_j\). Both A8 and B checked this. I rechecked the three-gluon contraction by hand: \(u_j(w_k)u_i(p_j-p_k)+u_i(w_k)u_j(p_k-p_i)=2[ij]\,d(p_i+p_j,w_k)=-2[ij]\). It uses \(k=-p_i-p_j\) and \(d(p_k,w_k)=1\).
   - The section counts are correct: the \(S_7\)-sign multiplicity in \(S_{(9,9,2,2,1,1)}(V_6)\) equals the invariant multiplicity in \(S_{(8,8,1,1)}(V_6)\), both 41. The \(S_8\)-sign multiplicity in \(S_{(10,10,2,2,1,1)}(V_7)\) is 877, with dimension 35,135,100.
   - The terminal fibres are \(\dim S_{(2,2,1,1)}(\mathbb C^4)=6\) and \(\dim S_{(2,2,1,1)}(\mathbb C^5)=45\). The Casimir formulas have their only zero at \(\nu=(2,2,1,1)\) and the lowest grade.
   - A8's integer-flag merger replays exactly.
   - **Third implementation** (`scripts/g24_merger_indep.py`, `out/g24_merger_indep.txt`): my own code, with no use of B's 41 patterns, at prime 10007.
     - \(S_7\)-symmetrized products (4-row minor × seven 2-row brackets) on random conserved seven-label rows span a space of rank exactly 41. It took 353 random patterns to reach 41; 40 further nonzero patterns did not raise the rank. This confirms the character count and that such products span the section space.
     - The alternating pair-merger as described in NOTE-B-0005-12 has determinant \(9148\bmod10007\) on 41 random eight-label targets. The inputs are integers, so the merger is injective over \(\mathbb Q\).

   **Verified.**

*Collinear (8,1) hook (NOTE-B-0005-2).* The overlap row \((8,18/7,0,192,-72,0)\) equals \(-6/5\) times the archived collinear row \((-20/3,-15/7,0,-160,60,0)\), with matching zero pattern. So the restriction is nonzero on the irreducible \((8,1)\) and injective. Hence every class with zero rank-two read has zero \((8,1)\) projection. The arithmetic is verified; the replay `B5_overlap_replay.py` needs the 8 Nov archive.

*Localization-injective soft line (NOTE-B-0005-17, A9).* The argument is logically correct:

- localization at the four longitudinal units lands in an all-hard open where NOTE-B-0005-14 gives empty support for consistent classes;
- the Tate complexes have one-dimensional middle cohomology with isomorphic transitions;
- so the read is zero.

However, the Tate ranks (40,184,410; 34,149) and their two shifts were "replayed" by A9 *by running B's script* (`A0009_localization.py` calls `B5_soft_longitudinal.py`). Only the Clifford injectivity (Gram \(20\cdot I_7\)) is A9's own. I replayed B's script in the sandbox with the same result. That confirms reproducibility, not independence.

*Paper wording.*

- "every consistent seven-field class … is supported on soft or collinear loci" holds in the sense of local restrictions. NOTE-B-0005-14 itself says it "makes no claim that cochain primitives glue", and B7 NOTE-35 shows that a Čech gluing class survives even when all stalks vanish. The sentence needs that qualifier (C7).
- Prop. 6.3's status should record this audit and the replay (C8).

### 4.5 G2.5 — the common lower fill (§6.4–6.6; A10, A11, B6, NOTE-A-0011-12/17, P7)

*Numbers.* All are confirmed exactly by independent assembly (`out/g25_assemble.json`, `out/g25_linear.json`):

- \(GX=(-36,-2640,-105/4,10665/4,8640,244755/8,104895/2,88,-320)\);
- ranks 4/4 on nine reads and 5/5 on ten;
- \(v_*=(0,12,2,8,0,-5,0,-8)/504\) and \(v_{**}=(1/189,1/42,1/252,1/63,0,-5/504,0,-1/63)\), with zero residual on all ten;
- \(F=(-36864,282624,\tfrac{688128}5,-\tfrac{3022848}5,-995328,\tfrac{3451392}5,\tfrac{801792}5,-\tfrac{1552896}5\mid-\tfrac{31040}7)\);
- \(F(GX-Dv_*)=-4096/21\), \(F(Dh_0)=-36864\), shift \(1/189\), minor \(2877175684489700966400\), \(189^{-1}\equiv12830\pmod{65537}\).

The 3330 row decomposes as regular polynomial 0, ordered inner exchange 0 and oriented wall −36, with \(h_1\) entry −1512. The 3210 collision functional is identically zero on all columns: regular \(-984704/3\) and inner \(+984704/3\), i.e. \(\mp1256/15\) after normalization.

*How much the reads test.* Membership of \(GX\) in the column space of \(D\) is tested by the left kernel of \(D\): linear relations among the reads that hold on all sextic transports.

- On the nine reads the left kernel has dimension 5. One relation is an **identity of the functionals themselves**: \(3111B_1=\tfrac{12}{7}\,3111B_0\) on every column including \(GX\) (B6's "redundant second 3111 label"; the paper's "two proportional 3111"). It tests nothing.
- The remaining **four genuine conditions**, all satisfied by \(GX\) over \(\mathbb Q\), are:
  1. \(a+b+c=0\) on the 3210 coefficients. This is the collinear specialization; it holds on all eight sextic columns and on \(GX\), where the regular part \(-984704/3\) cancels the inner exchange.
  2. \(3111B_0=\tfrac{441}{10}(3a+b+d)\).
  3. \(3321B_0=-\tfrac49\,3330+\tfrac1{120}\,d\).
  4. \(2\cdot3321B_0+3321B_1=4\cdot3330\). B6 reports this as an identity "on all eight homogeneous sextics and GX"; B5 interprets it as both reads seeing the same hard-only predecessor combination.
- If (1) and (4) hold for every Wess–Zumino-consistent class for structural reasons (collinear vanishing; common hard-only predecessor), the minimal reads test only **two** independent conditions. I could not decide this; the paper should at least say "four".
- The tenth read \(F\) adds a column \(Dh_0\) that vanishes on all nine minimal reads with \(F(Dh_0)\neq0\). Rank and augmented rank therefore both rise to 5 whatever \(F(GX)\) is. **\(F\) imposes no membership condition.** Its value is that it raises \(\operatorname{rank}L_7\) to 5 and fixes the \(h_0\) coefficient \(1/189\).

*Completeness (§6.5).* The paper's bullets match REPORT-B-0007:

- one-origin [21] of dimension 7 with minimal rank 4;
- two-origin [3]⊕[21] of dimension 5+3, with five further directions unseen;
- local \(H^1\) intervals summing to at least \(5+36+21+99+28=189\), so codimension at least 179 after ten lower columns;
- the Čech remainder.

**Completeness is open, correctly stated.** The paper's "What is not claimed" correctly withholds global membership from ten reads. But the abstract, §1.2 item 5, table row 20 and §6.6 present "all ten reads" as the evidence, which overstates it (C9–C12).

*Minor.* §6.4 says "four 3210 flags". The rows are the four 3210 *coefficients* \(a,b,c,d\), recovered from three ordinary flags and one collision flag; \(-2796970176000\) is the determinant of that system.

*Replay.* The evidence map cites `A0011_nine.py` and `A0011_ten.py`. These import `seven_mhv_global` through a hard-coded path into the private archive, so as shipped they do not run from the workspace. In the sandbox, with the archive modules taken from the workspace zip, both reproduce their receipts exactly. The 3330 read was regenerated at root level and matches.

Replays that need no archive are `audit_higher_fill.py` (strategy audit) and this audit's `g25_assemble.py`/`g25_linear.py`. The 3210, 3111 and 3321 root values could not be regenerated, because their evaluator loads a Windows-only DLL (`B6_orbit_native.dll`). For those rows the replay is at receipt level (C13).

## 5. Cross-cutting findings

1. **Replays depend on a private archive through hard-coded paths.** These scripts import code or data from `vendor/Codex/2026-11-08/continue-the-i8-deformation-proof-project/work` and from paths under `…\I8r13\…`, `…\i8u4\…` or `…\I8-allorder\…`, by absolute Windows paths or `Path.home()`:
   - B4, B5 (`B5_fourspan_*`, `B5_merge_certificate.py`, `B5_overlap_replay.py`, `B5_soft_*`);
   - the A10/A11 root evaluators;
   - `A0011_nine.py`.

   The code they need is largely present inside the workspace zip `I8-all-order-handoff-20261110.zip`; 36/38 B4 archive inputs are hash-identical there. However:
   - two B4 matrices exist nowhere in the workspace;
   - two evaluators load Windows-only DLLs. `A0010_jetllvm.dll` is an accelerator for a NumPy reference path, but it is imported unconditionally, so a two-line patch is needed. `B6_orbit_native.dll` has no fallback that I found.

   Appendix A's remark that workspace files must be copied before release understates this. The archive subset, the two missing matrices and Linux-portable paths must be packaged, or the claims restated against receipt-level replays.
2. **Status labels.**
   - Row 4 (finite-jet) can cite the audited P2 route.
   - Row 17 should say that the six-field image minor cannot be replayed from project files, and the premises should be stated.
   - Row 19 should carry the NOTE-9 caveat.
   - Row 20 should state the number of genuine conditions.
3. **No error affects the scope remark of Theorem 6.4.** Its statement that no global fill, value of \(\chi_9\) or quantum read follows is accurate.

## 6. Proposed text corrections for the paper-3 draft

Old text is quoted from the 17:01Z snapshot (`snapshot/paper3-src-1701Z/`). "→" gives the replacement. Every "Old" string was checked mechanically to occur verbatim in that snapshot (`scripts/check_old_strings.py`, output `out/check_old_strings.txt`).

**C1** (`sec-intro.tex`, table row 4)

Old: `single agent (A2); implied by item 9`

New: `G2 audit (a); also a corollary of item 9 (Theorem~\ref{thm:detector}, audited P2)`

**C1b** (`sec-classical.tex`, after the proof of Lemma \ref{lem:finitejet})

Old: `The guaranteed detector of \S\ref{sec:detector} implies a stronger, relative version of this lemma on a fixed nine-plane; that version is covered by the strategy audit.`

New: `Equivalently, if \(\pi_{11}[O]=0\) then \(r_9\pi_{11}O=-r_9\pi_{11}sB\in\operatorname{im}M\), contradicting Theorem~\ref{thm:detector}; so the lemma is a corollary of the audited relative nine-plane detector (strategy audit, P2). The direct argument above was checked in the G2 audit, including the arity window of the released ten-wave proof.`

**C1c** (`sec-intro.tex`, new §"Logical map" in the 17:01Z draft, second bullet; logical attribution)

The step from \(f(r_9\pi_{11}\A)=-b^3\) to \(\pi_{11}[\A]\ne0\) follows from \(f\) killing ambient boundaries, not from the lemma. The lemma gives "cancellation ⇒ \(\pi_{11}[\A]\neq0\)" directly.

Old: `\item Cancellation \(\Rightarrow\) \(f(r_9\pi_{11}\A)=-b^3\) on the guaranteed detector (Theorem~\ref{thm:detector}) \(\Rightarrow\) \(\pi_{11}[\A]\ne0\) (Lemma~\ref{lem:finitejet}) \(\Rightarrow\) an admissible matched scheme for pure CJS cannot preserve the full local Ward identities exactly (Remark~\ref{rem:wardPreserving}).`

New: `\item Cancellation \(\Rightarrow\) \(\pi_{11}[\A]=-b^3\pi_{11}[O]\ne0\) (Lemma~\ref{lem:finitejet}); quantitatively, \(f(r_9\pi_{11}\A)=-b^3\) on the guaranteed detector (Theorem~\ref{thm:detector}). Either statement implies that an admissible matched scheme for pure CJS cannot preserve the full local Ward identities exactly (Remark~\ref{rem:wardPreserving}).`

**C2** (`sec-seven.tex`, Proposition \ref{prop:456})

Old: `\stL\ The invariant polynomial ghost-one Ward cohomology at relative weight eighteen, in the supersymmetry-leading sector, vanishes at four, five and six physical fields. Seven physical fields (total valence eight with the supersymmetry ghost) is the first possible lower-point detector.`

New: `\stL\ Assume the free stationary comparison \(H^{12}_{\rm free,stat}(n,9)\simeq H^1_Q(M_n;20)\) (CHI9~\S4.1), the tree BV elimination of CHI9~\S4.2 and the release's kinetic and one-particle normalization. Then the invariant polynomial ghost-one Ward cohomology \(H^1_Q(M_n;20)\) at relative weight eighteen, in the supersymmetry-leading sector, vanishes for \(n=4,5,6\) physical fields. Hence a read with one supersymmetry ghost needs at least seven physical fields (total valence eight) to see a candidate anomaly or \([O]\). Components with bosonic ghosts or antifields are not classified here.`

**C3** (`sec-seven.tex`, after the table)

Old: `Evidence: B4. This lower bound applies both to a general candidate anomaly and to \([O]\).`

New: `Evidence: B4 and NOTES B-0004-1..4. The four- and five-field steps were rechecked in the G2 audit (Čech gluing; \(S_5\) Molien counts \(1,0,1,1,2,2,5\) giving the four-dimensional Gram target; Spin(7)-invariants of \(\Lambda^\bullet 8_s\) at degrees \(0,4,8\); dominant flag degrees). At six fields, the G2 audit replayed the compatibility ranks 31, 45, 46 and the spherical counts, which give the upper bound 83. The 83-square image minor that gives the matching lower bound uses two archived matrices that are not in the project files, and has not been replayed. In the supersymmetry-ghost read, this lower bound applies both to a general candidate anomaly and to \([O]\).`

Also, table row 17 (`sec-intro.tex`): replace `single agent (B4)` with `single agent (B4); 4 and 5 fields rechecked (G2 audit); 6-field image minor not replayable`.

**C4** (`sec-seven.tex`, status paragraph of Proposition \ref{prop:sevenbounds})

Old (17:01Z): `\emph{Status.} The upper bound is \stL\ (B5), under the archive's stationary/physical comparison and Gram-extension premises: for every regular invariant seven-field cocycle, restriction to a fixed nondegenerate six-plane admits a regular primitive, and multiplying once by the six-momentum Gram determinant gives a global primitive; the exponent one is sharp.`

New: `\emph{Status.} The upper bound is \stL\ (B5), under the archive's stationary/physical comparison and Gram-extension premises: for every regular invariant seven-field cocycle, restriction to a fixed nondegenerate six-plane admits a regular primitive, and multiplying once by the six-momentum Gram determinant gives a global primitive; the exponent one is sharp. The count is \(2231-761+2=1472\), with the leading angular-two target of CHI9 and the 761 certified contact directions of CHI9-SEVEN. Track B's enlarged rotation-equation and contact ranks on the same target sum to \(1451+783=2234>2231\) (NOTE-B-0005-9). This inconsistency is unresolved. The bound 1472 does not use the rotation equations, and every combination involving only the 761 released directions is consistent (\(1451+761=2212\)). The bound stands if the error lies in the 15 new rotation rows or the four new hook columns; it would change if the target were larger than 2231.`

**C5** (`sec-seven.tex`, Remark "a failed simplification")

Old (17:01Z): `A sequence of sharper upper bounds (\(\le756,102,33,13\)) was put on hold by track B itself after it found an inconsistent rank count (2234 against 2231), and was not used in its final report; this self-correction is recorded in the steering log.`

New: `A sequence of sharper upper bounds (\(\le756,102,33,13\)), obtained by combining four-span rotation equations with contact-image ranks, was put on hold by track B itself after it found an inconsistent rank count (\(1451+783=2234\) against the target dimension \(2231\)), and was not used in its final report; this self-correction is recorded in the steering log. The cause has not been located. The same target and a 761-dimensional part of the same contact image enter the bound 1472 (Proposition~\ref{prop:sevenbounds}). A related expectation was also refuted (INSTR-B-0005; B5, A10): that the seven-field class of \([O]\) would not depend on the lower-order choices. The compatible sextic change \(h_1\) moves the \(3330\) read by \(-1512\).`

The first sentence of the remark (the "one dimensional" expectation, now sourced to TWO-LOOP-STRATEGY) is accurate and needs no change.

**C6** (`sec-intro.tex`, table row 19)

Old: `lower bound: strategy audit, P7, under the stationary transfer; upper bound: single agent (B5)`

New: `lower bound: strategy audit, P7, under the stationary transfer, rechecked (G2 audit); upper bound: single agent (B5), subject to the unresolved NOTE-B-0005-9 inconsistency`

**C7** (`sec-seven.tex`, after Proposition \ref{prop:blind})

Old: `Given Proposition~\ref{prop:blind}, every consistent seven-field class, including that of \(O\), is supported on soft or collinear loci (NOTE-B-0005-14, \stL).`

New: `Given Proposition~\ref{prop:blind}, the local restriction of every consistent seven-field class, including that of \(O\), vanishes at all-hard noncollinear momenta, so its local support lies on soft or collinear loci (NOTE-B-0005-14, \stL). This does not exclude a gluing (\v{C}ech) contribution (\S\ref{sec:completeness}). For a two-loop breaking the argument uses the lower restoration through six fields of Proposition~\ref{prop:456}.`

**C8** (`sec-seven.tex`, paragraph after Proposition \ref{prop:blind})

Old: `The independent arithmetic used fresh flags at the prime 1013 (minors 443 and 283) and an integer evaluation of a full matrix element (A8). This is a worker-to-worker audit.`

New: `The independent arithmetic used fresh flags at the prime 1013 (minors 443 and 283) and an integer evaluation of a full matrix element (A8). This is a worker-to-worker audit. The G2 audit replayed A8's and B's merger certificates and wrote a third implementation with its own generators (rank exactly 41; merger determinant \(9148\bmod10007\)). It also recomputed the input data independently: the 41 and 877 section counts by \(S_7\) and \(S_8\) characters; the unique Casimir zero at \((2,2,1,1)\); and, on the fixed Cartan-pure slice, \(\dim R=8\), vanishing vector bilinears, two-form bilinears \(f(c)\,p_1\wedge p_2\) with \(f\) nondegenerate, and a five-dimensional annihilator at a pure point (verdict (b)).`

Also, table row 18: append `; G2 audit (b)`.

**C9** (`main.tex`, abstract)

Old: `The first possible detector has seven physical fields, and on all ten seven-field reads computed completely the obstruction lies in the image of changes of the lower-order data.`

New: `A supersymmetry-ghost detector needs at least seven physical fields. On the nine minimal seven-field reads, which impose four independent linear conditions, the obstruction lies in the image of a single rational change of the lower-order data. These reads are not a complete set of seven-field tests.`

**C10** (`sec-intro.tex`, item 5)

Old: `No candidate anomaly exists at four, five or six physical fields. At seven, every completely computed read of the obstruction lies in the image of lower-order changes.`

New: `In the supersymmetry-ghost read, no candidate anomaly exists at four, five or six physical fields. At seven, every completely computed read of the obstruction lies in the image of lower-order changes; these reads impose four independent conditions and are not a complete set of seven-field tests.`

**C11** (`sec-intro.tex`, table row 20)

Old: `One rational lower change fills all nine minimal and the first higher seven-field read: \(v_{**}=v_*+h_0/189\)`

New: `One rational lower change fills all nine minimal and the first higher seven-field read: \(v_{**}=v_*+h_0/189\) (four independent conditions; the higher read adds rank, not a condition)`

Also, its status: `strategy audit, P7 (verified with corrections)` → `strategy audit, P7, and G2 audit (verified with corrections)`.

**C12** (`sec-seven.tex`, §\ref{sec:fill})

(a) Old: `one \(3330\), four \(3210\) flags, two proportional \(3111\) and two \(3321\)`

New: `one \(3330\), the four \(3210\) coefficients \(a,b,c,d\) (from three ordinary flags and one collision flag), two proportional \(3111\) and two \(3321\)`

(b) Insert in Remark [scope], after its first sentence:

`The nine reads are eight independent functionals: the second \(3111\) label is \(12/7\) times the first on every column. Membership on them therefore amounts to four independent rational identities satisfied by \(GX\): \(a+b+c=0\); \(3111B_0=\tfrac{441}{10}(3a+b+d)\); \(3321B_0=-\tfrac49\,3330+\tfrac1{120}d\); and \(2\cdot3321B_0+3321B_1=4\cdot3330\). The first is the collinear specialization, and the last was observed in B6 to hold on all sextics. If both hold for every Wess--Zumino-consistent class, only two conditions are discriminating. Since \(Dh_0\) vanishes on the nine minimal reads while \(F(Dh_0)\ne0\), membership on the tenth read is automatic: \(F\) raises the lower bound on \(\dim L_7\) to five but imposes no further condition.`

(c) §\ref{sec:completeness}, first bullet

Old: `The minimal reads have rank four on the one-origin space, so three directions are unseen there.`

New: `The minimal reads have rank four on the one-origin space and rank three on the two-origin space, so three and five directions are unseen there.`

(d) §Interpretation

Old: `All seven-field reads computed completely so far are blind: \(O\) is removable on them by one explicit rational sextic change.`

New: `All seven-field reads computed completely so far are blind: \(O\) is removable on them by one explicit rational sextic change. They impose four independent linear conditions.`

**C13** (`app-evidence.tex`, row "Seven-field bounds, fills", replay column)

Old: `\ev{A0011_nine.py}, \ev{A0011_ten.py}; \ev{verify_strategy.py}, \ev{verify_higher_row.py}; \ev{audit_higher_fill.py}`

New: `\ev{audit_higher_fill.py}; \ev{work/audit-paper3-g2/scripts/g25_assemble.py}, \ev{g25_linear.py} (receipt level, no archive needed); \ev{verify_higher_row.py}; \ev{A0011_nine.py}, \ev{A0011_ten.py} and the 3330 root evaluator \ev{A0010_Q3330.py --cold} (need the archived modules, see below)`

Also, row "4, 5, 6 fields": replace `per report` with `\ev{replay_B4.py} (needs the archived modules; two matrices for the six-field image minor are missing from the project files); four- and five-field counts: \ev{work/audit-paper3-g2/scripts/}`.

Also, after the first paragraph of Appendix A, add: `Several replays (B4, B5, A10 and A11 root evaluators) import modules from a private agent archive through absolute Windows paths. Most of these modules are contained in \ev{I8-all-order-handoff-20261110.zip}; the G2 audit replayed them on Linux from that copy (\ev{work/audit-paper3-g2/scripts/sandbox/}). Two matrices used by B4 (\ev{five-complete-matrix-1009-0-210.npy}, \ev{five-angular-fibre-1009.npz}) are not in the project files, and two evaluators load Windows-only libraries. These must be packaged, with portable paths, before release.`

**C14** (`sec-classical.tex`, §\ref{sec:chi9}, optional)

After `has at most 2,234 coordinates and at most 1,472 conditions`, add `(the consistency question of NOTE-B-0005-9, \S\ref{sec:sevenbounds}, concerns the same target)`.

## 7. Replay instructions

From `I8-workspace/work/audit-paper3-g2/` use any Python ≥ 3.10. Nothing outside this folder is read.

```bash
cd inputs && sha256sum -c ../inputs.sha256 && cd ../scripts      # 29 byte-copied receipts
python3 -I -B g25_assemble.py > ../out/g25_assemble.json            # ten reads over Q (fractions only)
python3 -I -B g25_linear.py ../out/g25_assemble.json > ../out/g25_linear.json
python3 -I -B molien_s5.py            # S5 counts 1,0,1,1,2,2,5; target 4
python3 -I -B g22_spin7_invariants.py # Spin(7) invariants in Lambda^d 8_s at d=0,4,8
python3 -I -B g24_sections.py         # 41 (S7) and 877 (S8); dim 35,135,100
python3 -I -B g24_eigen_scan.py       # unique Casimir zero (2,2,1,1)
python3 -I -B g24_pure_slice.py       # needs SymPy; Cartan-pure slice facts
python3 -I -B g2_small_checks.py      # bookkeeping: 1472, NOTE-9 rank sums, -6/5, 189, ...
python3 -I -B g24_merger_indep.py     # needs NumPy; about 90 s; merger det 9148 mod 10007, rank 41
```

The run times are about one second each, except about two seconds for `g24_pure_slice.py` and about 90 seconds for `g24_merger_indep.py`. The outputs in `out/` were produced on the project computer's Linux VM (Python 3.10.12, NumPy 2.2.6, SymPy 1.14). The exception is `g24_merger_indep.txt`: its run exceeds the VM's 45-second call limit, so it was produced in the auditor's cloud container (Python 3.13.18, NumPy 2.5.3). `g24_pure_slice.py` was run in both places with identical output.

**Replays of others' code** were done in a VM-local sandbox, never in the originals. To rebuild it:

```bash
NL="$HOME/mnt/nLab materials" S="$HOME/sbx" bash scripts/sandbox/setup_sandbox.sh   # prints the PYTHONPATH to export
pip install --user python-flint==0.9.0                                              # numpy, sympy assumed present
```

Then run the following, each in its own sandbox directory:

| Command (directory) | Result | Time |
|---|---|---|
| `python3 -B -X utf8 $S/cold3330.py` (any) | Regenerates and compares all 54 contacts and 540 partitions (`out/cold3330_regenerated.json`). Resumable; it was run in 40 s chunks because the VM limits a call to 45 s. | about 6 min |
| `python3 -B -X utf8 A0010_topwall.py`, `A0010_absolute.py`, `A0010_Q3330.py`, `A0011_nine.py`, `A0011_ten.py`, `A0008_merge.py` (`loop/two-loop-A/work`) | Identical receipts | seconds |
| `python3 -B -X utf8 $S/b4_partial.py` (any) | Partial B4 certificate (`out/b4_partial_replay.json`) | 3 s |
| `python3 -B -X utf8 B5_merge_certificate.py`, `B5_soft_longitudinal.py`, `B5_pure_cut_control.py` (`loop/two-loop-B/work`) | As in §3, item 5 | ≤ 20 s each |
| `python3 -B -X utf8 audit_higher_fill.py` (`work/audit-two-loop-strategy`) | As in §3, item 5 | — |
| `python3 -B -X utf8 verify_higher_row.py` (`work/two-loop-strategy`) | As in §3, item 5 | — |

Not replayable from the project files: the B4 six-field image minor and first jet (two matrices missing), and the 3210/3111/3321 root evaluators (Windows-only DLL).

## 8. Inputs, hashes and limits

- `inputs/` holds byte copies, with hashes in `inputs.sha256`. Examples: `A0011-nine.json` `ceec3913…aec2e`, `A0011-ten.json` `e3769c63…5e183`, `audit-higher-roots.json` (strategy audit), the 3210/3330 receipts and the B6 3111/3321 receipts.
- `documents.sha256` hashes the 50 reports, notes, handoffs and released documents I reviewed. Examples: REPORT-A-0002, B-0004…7, A-0008…11, NOTES B-0004-1…4 and B-0005-1…17, STEERING, CHI9, CHI9-SEVEN, CLAIMS.yaml, the order-three `main.tex`.
- `snapshot/paper3-src.sha256` (16:27Z) and `snapshot/paper3-src-1701Z.sha256` (17:01Z) hash the two audited draft versions.

**Limits of this audit.**

- Root-level regeneration was possible only for the 3330 read: its contacts, inner partitions and wall. It used the archived evaluator, so it tests reproducibility across platforms, not an independent physics implementation. The other nine reads were re-assembled independently from their rational receipts.
- I did not verify the *validity* of the six-field compatibility equations (only their ranks), the image minor (inputs missing), the single-Gram reduction's archived steps, or the claim that every one of the ten reads kills all regular rigid boundaries.
- I did not attempt the decisive NOTE-9 check described in §4.3.
- No result here has been reviewed by a human expert.
