# Memo 23. A full marked-path contribution at the Chern-Simons junction

20 November 2026. On the released A12 one-gravitino lift, fixture 0, orientation 0, trace axis 0, the CS volume read of the rigid-spin-to-field mixing path is
\[
                      70663751833/28443289190400 .
\]
This includes both independent order sums, every position of the external supersymmetry ghost on the all-form path, and both kinds of critical two-background contact on that path. I specify the unit CS volume and stripped overall sign below. The coupling of the metric stress at the same two right form slots is a second junction. Neither the sector here nor an individual allocation is the matched anomaly.

## Endpoints and signs

Use line A with four neutral forms and one charged upper form, labels \(\{0,2,8,4,5\}\). Line B has \(\{1,6,9,3,7\}\), including the charged gravitino. Both right sources are three-forms. At the transformation junction line A supplies the first spin FP ghost \(\eta\) and line B a gravitino \(\psi\). The coefficient of the unit CS cubic on the two right field strengths \(f,g\) is
\[
 [\,\delta_\eta C(\psi)\wedge f\wedge g\,]_{\rm vol},
 \qquad \delta_\eta C(\psi)=-\tfrac14\sum_v G_2(\eta,\psi^v)\wedge e_v .
\]
Use the ordered Witt volume \(+1\) for this particular functional, \(\beta(1,\Omega)=1\), and \(+p_R\) at both right derivative marks. The orientation factor for the actual action cubic relative to this unit volume is specified by the ordinary \(C\)-to-\(C\) step in MIXED-BOTTOM-WARD.md. The left input ghost at the rigid mixing vertex is the released exterior top \(\Omega\). The 4,875 entries of hard-first-marked.json give the fully integrated second line with all 120 orderings. Thus its four-form read on line A is known before evaluating A. In the volume contraction there are 450 nonzero pairs of a spin mask and a right four-form coordinate. The associated right three-form source, for each fixed left spin read and arbitrary \(p_R\), has the form \(\iota_{p_R}U_4\). Exact off-shell transversality is important for marks near this end.

The incoming dynamical form in the rigid transformation has derivative \(-p\), exactly as in bottom_susy.Qbos. Both its sign and that of the linearized spin connection matter. The initial diagnostic hard_bare_mark.py used \(+p\) in the incoming form term. hard_bare_positions.py separates that term, reverses it, and agrees with a direct unpinched replay in the \(-p\) convention. A spin FP propagator followed by an ordinary external flux contributes \(+\slashed L\gamma(F)/(12D_L)\) when writing a factor \(K_0^{-1}V\). Indeed its free gauge-condition operator on the incoming momentum is \(-\slashed L\), and the flat trace of the external flux transformation is \(-\gamma(F)/12\). Strip the common minus on the bare spin-ghost propagator at the rigid mark. Use the same stripped mark for the contact at which the rigid parameter and one background \(F\) occur together. Finally \((K_0+V)^{-1}\) alternates by the number of vertices, so both six-denominator contacts are **subtracted** from the seven-denominator family. As a check of their relative sign, the paired metric contact and divergence factor cancel exactly for every two-neutral pair before integration (Memo 24).

## Exhaustion for these fixed slots

With five external matter waves on each path, the bare mark plus five ordinary cubic steps gives seven denominators on A and six on B. Six denominators on A can also contribute. Either the rigid mark shares a vertex with one external form, or two of the forms share an ordinary Hessian and the rigid mark remains bare. Further coalescences bring a positive power of the vanishing external Symanzik polynomial. Coalescing two vertices on B also kills that line. The ordinary spin-ghost flux coupling is linear in \(F\). On the bosonic part, the only two-form-background Hessian is the metric-to-metric one from \(HHFF\). The CS action has no higher derivative in the fields. For the assigned spin/RS transformation and CS action, neither has room to place another external three-form at a junction.

Let \(d\) count the ordinary spin-ghost fluxes between the rigid mark and the left junction. On the bare family apply the two algebraic pinches in Memo 22. The three summands in order are the incoming form term, the metric trace, and the remaining stress divergence. For a charged upper \(F\) inside the spin prefix, its two adjacent slashes give zero through first normal order. If no slash follows it in the first pinched term, it acts either on \(\Omega\) or on \(\gamma(C)\Omega\), whose degrees are at least two. Four upper creators kill those states. Three consecutive neutral spin fluxes also give zero. Thus \(d\ge3\) vanishes, and every surviving prefix consists only of neutral forms. These arguments use the raw first-order Clifford algebra, including the contributions when the right derivative mark carries the normal.

For a joint rigid/flux mark, let \(S=H\cdot F-\tfrac12\mathrm{tr}(H)F\). Varying the symmetric coframe and all inverse frames in the flux transformation gives
\[
             \chi\,\delta_HT(F)=-\gamma(S)/12 .
\]
In fact twice the variation is the action of \(H\) on the output vector slot of \(T\), minus \(T(H\cdot F)\). Take the fixed flat gamma trace of those two terms. For the \(HHFF\) Hessian write \(J'(H;F,G)\) for the derivative of the metric source of \(-\sqrt{g}\langle F,G\rangle_g\). The free metric numerator acts as \(P J'=2(J'-g\,\mathrm{tr}J'/9)\). Its de Donder defect is \(2J'L\), giving \(\slashed L\gamma(J'L)\Omega/2\) at the adjacent bare mark. The trace term with \(L^2\) vanishes in this six-denominator family. If any ordinary flux separates the metric Hessian from the bare mark, the intervening step again produces an exactly transverse form and a metric defect divisible by the next inverse propagator, so its strict first normal coefficient vanishes. This leaves one placement for each unordered fused pair and order of the other forms.

## Results

All entries include both simplex integrations and 120 orderings of the companion line. The first three columns sum the \(120\) matter orders on the marked line with the ghost at position \(d\). The final two columns are the contact coefficients *before* their common relative minus.

| \(d\) | Incoming \(C\) | Metric trace | Stress divergence | Rigid/flux contact | \(HHFF\) contact |
|---:|---:|---:|---:|---:|---:|
| 0 | \(33686220109/23702740992000\) | \(-68142601/5267275776000\) | \(6676697/5374771200\) | \(-1420584401/1185137049600\) | \(274557481/188116992000\) |
| 1 | \(3896018489/71108222976000\) | 0 | \(-585650327/14814213120000\) | \(-100152701/2539579392000\) | \(-585650327/14814213120000\) |
| 2 | \(7470511/3555411148800\) | 0 | \(7352707/1185137049600\) | \(1426219/888852787200\) | \(7352707/1185137049600\) |

The trivalent sum is \(1901469060829/711082229760000\), and the two six-denominator contacts sum to \(3746535139/19752284160000\). Their difference gives the number above. There are respectively 78, 44 and 13 nonzero matter orders in the trivalent sum at \(d=0,1,2\). The sign of the incoming form is already included in this table.

## Verification

The independently integrated seven-denominator replay differentiates the *original* unfactored eight momentum factors, including the right CS derivative. It uses three independent square-zero variables with axes \(n,n,n\) or \(n,e_i,f_i\), first integrates with the duplicate-node weight \(u_d\), and uses the degree-seven simplex rule. The pinched approach uses a degree-five rule on two different six-point mean lists. For example at \(d=0\), order 02845, the full companion line projected on the spin-mask-15 output gives \(28413821/438939648000\) in both evaluations. At \(d=2\), order 02458, all 32 such rows agree; mask 3 yields \(72945563/35554111488000\). The original and closed gamma-traced \(HF\) tensors agree on 792 tests. The \(HHFF\) formula obeys both Hessian symmetry and flux exchange on 13,068 comparisons. Memo 24 supplies a second evaluation of the complete ordering sum from simpler Ward-reduced operators.

Replays, using Python with bytecode disabled:

- hard_bare_cs.py - 78fee137493a6eab5da428ec5b647019dfc57c54d0429cf583f3fe9a73b9aa2c. Constructs the unit-volume companion read; its stand-alone endpoint diagnostic uses the earlier positive incoming-form sign.
- hard_bare_positions.py --check-pruning --full - bcd5e76c2e225afa0acd101a8828cf7d7c7cfaa833b23e81ef1bf6c755ad0970
- hard_bare_direct.py 02458 2 3 - 3292da45a0e1c64d403dad75ab77d677d52086995f1411bf6ecd99d9d43e2aa2
- hard_flux_contact.py - a1c8d424c08c9407fbd41d3777baa53fd41dc25b4435334c245a36000a53acce
- hard_cs_contacts.py --full - b2faa70cbfdf8ab8b1640bb6b65d16e136986f21b01e6e00db2405f86281b01b
