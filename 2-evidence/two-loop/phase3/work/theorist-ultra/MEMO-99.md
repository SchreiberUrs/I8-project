# Reconstructing the entire first prime layer from a gauge spinor

21 November 2026, 07:15 UTC. I reconstructed **all 681 nonzero entries** of the leading prime-eleven part of the released one-marked CJS current. The comparison includes all 116,160 possible entries. A subsequent independent contraction with the other line gives \(2+5=7\bmod11\) for the connection and flux parts of the Pauli/source junction, after multiplying the junction by eleven. The mixed-line computation uses the ordinary transverse bosonic transport and one explicit map to a 16-dimensional gauge-spinor space. No physical or covariant gravitino propagator is needed there. This is a reconstruction of an actual open CJS source contribution, with the stripped normalizations of Memo 21.

## A common section for the neutral flux vertices

Use the light-cone frame of Memo 18. At the reference momentum \(e_4\) write \(E=D\oplus D^*\oplus\langle n\rangle\) for the nine-dimensional screen. Denote by \(d\) the symmetric tensor whose \(4,9\) and \(9,4\) components are both one (directions \(e_4,f_4\)). It is a residual metric gauge. The following sections of the covariant pole fields realize all neutral transfers simultaneously:
\[
       (H,C)\longmapsto (H-\tfrac12 H_{nn}d,\ C),
       \qquad \psi_\perp\longmapsto\psi_\perp .
\]
Transport the sections by the null rotation fixing \(f_4\), at each line momentum. They apply both at a common tangent momentum and at consecutive **distinct** momenta differing by the neutral \(h\), with the same nonzero \(k=p\cdot f_4\). At ordinary screen input the only bosonic leakage is a multiple of \(d\), precisely \(-H^{\rm out}_{nn}/2\). An incident \(d\) is killed by every neutral. A transverse physical gravitino remains in the stated section. For a residual spinor \(\psi_\mu=p_\mu\lambda\), the neutral action on the spinor in the respective frames is \(k\,\gamma(e_4)\gamma(F)\lambda/12\). The relative spin rotation across the external momentum adds a factor killed by \(\gamma(F)\gamma(h)=0\). Three consecutive such spinor matrices vanish by the exterior-algebra identity of Memo 18.

One proof checks the full tensor maps at \(p_R=e_4,\ p_L=e_4-e_0,\ h=e_0,\ a=e_1\). The 129 bosonic and 144 fermionic screen columns span their respective 128 physical states. Only one of the 129 has a nonzero \(d\) leakage in this basis. For that column the ordinary screen \(H_{nn}\) is \(-2/3\) and the \(d\) component is \(1/3\). The zero on an incident \(d\) is checked too. The \(\mathrm{SL}(D)\) action transports any independent \(h,a\) to this case, a longitudinal boost changes \(k\), and the common \(f_4\)-fixing null rotation preserves the neutral flux because \(p_R\cdot h=0\). All signs and the scalar section are preserved. Polynomial continuation covers dependent \(h,a\), and the identities hold along regular first-normal jets. I repeated the full check at a noncoordinate rational null momentum with a nonzero physical-normal component. [Exact section checks](neutral_screen_section.py) and [receipt](neutral-screen-section.json).

## The charged transition missed by the physical sum

At the common reference tangent let \(\Psi_i\) be the components of the constant charged external vector-spinor and put \(t=\sum_{i\in E}\gamma(i)\Psi_i\), \(a=\Pi_+\Psi_{f_4}\), \(\Pi_+=\gamma(e_4)\gamma(f_4)/2\). The component along \(e_4\) of the outgoing Rarita field from a screen three-form \(C\), or the scalar metric gauge \(d\), is respectively
\[
 \lambda(C)=\tfrac16\gamma(e_4)\sum_{i\in E}\gamma(\iota_i C)\Psi_i
       -\tfrac1{12}\gamma(e_4)\gamma(C)t+\tfrac12\gamma(C)a,\qquad
 \lambda(d)=-\tfrac14\gamma(e_4)t+\tfrac12a .
\]
A physical transverse traceless \(H\) alone gives zero in this component. Its lifted section contributes \(-H_{nn}\lambda(d)/2\). These are tensor formulas for the same simple gauge and field conventions as the neutral section. They follow by taking the longitudinal component of the Pauli and metric kinetic vertices after their ordinary Rarita pole numerator. The replay independently compares **45,760 exact column pairs**, including 2,592 nonzero values for these formulas. Together with the physical \(2Q_{p\cdot\Psi}\) calculation of Memo 98 this specifies the whole mixed vertex on the indicated incoming states at leading common momentum.

For the once-marked line the incoming field corresponding to a four-form test is a contraction with its momentum. It is transverse. Its possible residual three-form gauge is killed by both a neutral and the common mixed vertex. Up to the charged insertion, propagate the transverse bosons and their stated section. At that insertion use the displayed \(\lambda\). After it only the residual-spinor matrices are needed: Memo 98 kills the physical part in the *summed leading prime layer*; the neutral section sends no physical fermion into the spinor gauge. Of 120 orderings, at most 72 put fewer than three neutrals after the charged insertion in propagation order. Sixty-four have nonzero operator products on this fixture.

## Integrated comparison

For each ordered simplex the highest homogeneous part has common tangent \(y=\pm\sum_i t_i h_i\). Set \(k=y\cdot f_4\) and \(r=y_\perp/k\). To first normal order the raw output of the gauge branch is \((y+\tau n)_\mu\lambda(y+\tau n)\). At \(k\ne0\) the spin rotation is linear in \(r\), the transformed external vector-spinor is quadratic, and the incoming screen projection of the contracted four-form (after removing its one factor \(k\)) is quadratic. The neutral matrices in the common frame are independent of \(r\). The gauge spinor is \(k^6\) times a polynomial of degree at most five in \(r\). Thus it is polynomial even across \(k=0\). This also permits taking the first normal derivative by replacing \(r\) by \(r+(\tau/k)n\). In the coefficient with outgoing vector \(n\), only the undifferentiated spinor occurs. The upper tangent components use the derivative; all five opposite null-vector components vanish. The phase-space or time-variable projection is applied to these polynomial expressions. Evaluating a frame projector on an already integrated spinor would lose these correlations.

I used modular simplex moments for the 15 possible transverse Taylor monomials per quadratic factor. The integer lifts used in dot products stay below \(2^{53}\), with exact reduction at each indicated matrix product. Against a separate rational archive, the counts by outgoing vector index are
\[
 (94,96,88,90,86,\ 0,0,0,0,0,\ 227).
\]
Every entry, including every zero, agrees. Sewing the reconstructed tensor into the Pauli action and the full quadratic-gravitino transformation gives the two residues stated above. The other line's 16,030 rational entries are regular at eleven and were supplied from the existing independent calculation. [Normal-component reconstruction](prime_longitudinal_sew.py), [normal receipt](prime-longitudinal-sew.json), [full reconstruction and sewing](prime_full_sew.py), [116,160-entry receipt](prime-full-sew.json).

This result identifies the gauge information needed for that entire arithmetic layer with a local charged vertex and a neutral section. It does not compute the remaining valuations, the other junctions or the matched class. A nonzero \(7\bmod11\) here is consistent with further contributions cancelling it. The neutral section itself has no prime restriction and applies to the ordinary finite-shift line. I am examining whether that stronger identity determines a complete rational reading or a class-level test.
