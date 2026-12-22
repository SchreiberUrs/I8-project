r"""G4a audit: proposed Old/New text corrections for paper 3, with a verbatim checker.

Usage: python3 -I g4a_corrections.py <snapshot dir> <current src dir> <out.md>
For every correction it counts occurrences of Old in the snapshot file and in the current file
(both must be exactly 1 for a clean application) and writes the Old/New list as Markdown.
"""
import sys, hashlib
from pathlib import Path

C = []
def add(cid, f, old, new, note=''):
    C.append(dict(id=cid, file=f, old=old, new=new, note=note))

# ---------------- sec-seven.tex ----------------
add('W1', 'sec-seven.tex',
r'''\(5\le\dim H^1_{\rm rigid}(7)\le1472\), and \(\dim L_7\ge5\).''',
r'''\(\dim L_7\ge5\), hence \(\dim H^1_{\rm rigid}(7)\ge5\). Under premises (P1)--(P5) below, \(\dim H^1_{\rm rigid}(7)\le542\), and therefore \(\dim\bigl(H^1_{\rm rigid}(7)/L_7\bigr)\le537\).''',
'Supersedes the 1472 statement (and G2 C4).')

add('W2', 'sec-seven.tex',
r'''\emph{Status.} The upper bound is \stL\ (B5), under the archive's stationary/physical comparison and Gram-extension premises: for every regular invariant seven-field cocycle, restriction to a fixed nondegenerate six-plane admits a regular primitive, and multiplying once by the six-momentum Gram determinant gives a global primitive; the exponent one is sharp. The lower bound comes from the exact rank five of the sextic lower-change columns on ten reads (\S\ref{sec:fill}); the strategy audit verified it, with the qualification that it holds in the receiving rigid group when the stationary transfer applies (P7). If the classical source itself survived modulo all compatible lower changes at seven fields, it would contribute a sixth direction. The known global rigid classes are all lower-change transports. In particular \(\dim(H^1_{\rm rigid}(7)/L_7)\) can be anywhere between zero and \(1467\) on present knowledge.''',
r'''\emph{Status.} The lower bound comes from the exact rank five of the sextic lower-change columns on ten reads (\S\ref{sec:fill}); the strategy audit verified it, with the qualification that it holds in the receiving rigid group when the stationary transfer applies (P7). If the classical source itself survived modulo all compatible lower changes at seven fields, it would contribute a sixth direction. The known global rigid classes are all lower-change transports.

The upper bound is \stL\ (B11), partially audited: audit G4a replayed all its finite certificates and its arithmetic, but did not verify premise (P3). It replaces the released bound \(1472\), whose proof has a gap (Remark~\ref{rem:sevenwithdrawn}). Let \(H\) and \(T\) be the leading angular-four/six and angular-two parts of the forbidden seven-field data on the five-plane, \(Y\subseteq H\oplus T\) the space of simultaneous leading forbidden values of admissible representatives (including their homogeneous changes), and \(C\subseteq Y\) the image of genuine homogeneous contacts. Rank--nullity for \(Y\to H\), with (P3) on its kernel, gives
\[
 \dim H^1_{\rm rigid}(7)\;\le\;\dim Y-\dim C+7\;\le\;(403+2231-1446)-653+7\;=\;542 .
\]
Here \(403\) and \(2231\) are ambient section counts; \(1446=38+736+672\) is the rank of the four-span rotation rows evaluated on values only (no derivative rows); \(653=19+126+119+228+161\) is the rank of five correctly graded contact families on their isolating reads (scalar angular six; label \(220\) angular four; label \(400\) with the second \(220\) combination; label \(422\) and label \(440\) angular two), block triangular by \(\mathrm{Sp}(6)\) labels and exact rational couplings, with nonzero diagonal minors at the primes \(1009\) and \(1013\) on common integral frames; and \(4+3\) are the raw positive-jet ceilings. The premises are: (P1) every source in the class admits a regular primitive on a fixed nondegenerate six-plane (archive); (P2) the five-plane section and Fourier-parity counts (archive); (P3) on the kernel of \(Y\to H\) the rotation rows vanish (new, track B; argued in prose by subtracting a rotation-averaged local eleven-dimensional primitive on the hard-pair chart; the invariance of the difference under the internal rotation \(B_{e_{01}+e_{23}}\) is asserted, not derived: it would follow from stabilizer equivariance of the fixed-six-plane primitive if that rotation lies in its stabilizer at split four-spans, or from a generation lemma for local closed objects, and neither is written out); (P4) the successive-jet and normality/Euler extension once all forbidden parts vanish (archive); (P5) the five families are genuine homogeneous weight-20 contacts (archived recipes; their physical spinor degree \(24\) was checked). Without (P3) the same ingredients give only \(\dim H^1_{\rm rigid}(7)\le 403+2231-653+7=1988\), which does not recover \(1472\). Under (P1)--(P5), \(\dim(H^1_{\rm rigid}(7)/L_7)\) lies between zero and \(537\). No single-Gram primitive is asserted.''',
'Replaces the status paragraph; supersedes G2 C4.')

add('W3', 'sec-seven.tex',
r'''A sequence of sharper upper bounds (\(\le756,102,33,13\)) was put on hold by track B itself after it found an inconsistent rank count (2234 against 2231), and was not used in its final report; this self-correction is recorded in the steering log.
\end{remark}''',
r'''A sequence of sharper upper bounds (\(\le756,102,33,13\)) was put on hold by track B itself after it found an inconsistent rank count (first reported as \(2234\) against \(2231\); \(1461+779>2231\) in the final receipts). Its cause is the one described in Remark~\ref{rem:sevenwithdrawn}: rotation equations that are valid only on objects without high-angular parts were combined with contact ranks counted with unremoved high-angular values. The proofs of all four bounds are withdrawn. The inequality \(\le756\) follows again from Proposition~\ref{prop:sevenbounds} under (P1)--(P5); \(102\), \(33\) and \(13\) are unproved.
\end{remark}

\begin{remark}[the released bound \(1472\) has a gap]\label{rem:sevenwithdrawn}
The bound \(\dim H^1_{\rm rigid}(7)\le1472\) in the released archive (item \texttt{open-chi9} of \ev{I8/2-evidence/CLAIMS.yaml}; CHI9-SEVEN, \S5) was obtained as \(2234-762\). The angular-four/six part of the forbidden target was removed with a \(403\)-column family of lower-label contacts (\(258\) symmetric, \(126\) alternating, \(19\) scalar), leaving \(2231\) angular-two and three jet coordinates, from which \(761\) contact directions and one jet direction were subtracted. The argument is broken at two independent places (NOTE-9 check; track B, ALERT and B11; audit G4a).
(i) \emph{Grading.} The \(258\) symmetric columns have momentum weight \(22\), not \(20\). Each pairs two tensors of physical spinor degree ten and is dressed by two pair masses, so it has spinor degree \(28\) where weight \(20\) requires \(24\). Under a dilation of all physical spinors by \(\lambda\), every column scales by \(\lambda^{28}\) (checked on two published integral frames, with \(\lambda=2\) and \(\lambda=3\)). The \(258\)-square determinant certifies independence of weight-22 functions only.
(ii) \emph{Restoration.} Lower-label contacts cannot remove the high-angular parts of genuine hook contacts. At one rational split four-span an exact functional on three exterior coordinates vanishes on every value that the lower families can take there, with arbitrary coefficients, but not on a hook contact; it is nonzero on each of the \(204\) released hook columns. The subtraction of \(761\) presupposed that restoring the high-angular values leaves the hook reads unchanged.
The value \(1472\) is not known to be false. The archived single-Gram existence statement (a regular primitive after one multiplication by the six-momentum Gram determinant) and the 2,234-coordinate presentation of the seven-field system are unproved. No released theorem depends on them.
\end{remark}''',
'Supersedes G2 C5. Adds the label rem:sevenwithdrawn used by W2, W18.')

# ---------------- sec-intro.tex (status table) ----------------
add('W4', 'sec-intro.tex',
r'''19 & \(5\le\dim H^1_{\rm rigid}(7)\le1472\) & \ref{sec:sevenbounds} & lower bound: strategy audit, P7, under the stationary transfer; upper bound: single agent (B5) & \ev{REPORT-B-0005.md}; audit P7\\''',
r'''19 & \(5\le\dim H^1_{\rm rigid}(7)\); \(\le542\) under premises (P1)--(P5). The released bound \(1472\) has a proof gap & \ref{sec:sevenbounds} & lower bound: strategy audit, P7, under the stationary transfer; upper bound: single agent (B11), partially audited (G4a; premise (P3) unverified) & \ev{REPORT-B-0011.md}, \ev{ALERT.md}; \ev{work/note9-check/}; audit P7; audit G4a\\''',
'Supersedes G2 C6.')

add('W5', 'sec-intro.tex',
r'''10 & The released 262-observation separator does not survive on the absolute nine-plane & \ref{sec:absolute} & single agent (B9), independently reproduced in the strategy audit & \ev{NOTE-B-0009-4..5}; \ev{audit_plane_span.py}\\''',
r'''10 & The released 262-observation separator does not survive on the absolute nine-plane & \ref{sec:absolute} & single agent (B9, two contraction routines), independently reproduced in the strategy audit; determinant recomputed in audit G4a & \ev{NOTE-B-0009-4..5}; \ev{audit_plane_span.py}\\''')

add('W6', 'sec-intro.tex',
r'''11 & Absolute nine-plane class of \(O\) & \ref{sec:absolute} & open; B-0009 running (placeholder) & \ev{loop/two-loop-B/}\\''',
r'''11 & Absolute nine-plane class of \(O\): no direct classical decision; an absolute zero follows from perturbative type~II circle premises (Prediction~\ref{pred:absolute}) & \ref{sec:absolute} & direct: open; prediction: conditional (B9, single agent; premises classified in audit G4a) & \ev{REPORT-B-0009.md} \S\S B9.1--B9.2; NOTES B-0009-23..30\\''')

# ---------------- sec-classical.tex ----------------
add('W7', 'sec-classical.tex',
r'''The one-circle string argument of \S\ref{sec:circle} predicts an absolute zero.''',
r'''The one-circle string argument of \S\ref{sec:circle} predicts an absolute zero, and so does a separate perturbative type~II argument (Prediction~\ref{pred:absolute}).''')

add('W8', 'sec-classical.tex',
r'''The strategy audit assembled the matrix independently (determinant \(13632\bmod65537\)) and confirmed the conclusion.''',
r'''The strategy audit assembled the matrix independently (determinant \(13632\bmod65537\)) and confirmed the conclusion. Track B's second contraction routine gives \(585\bmod1009\) and \(13632\bmod65537\), and audit G4a recomputed the determinant of the strategy audit's matrix. (The \(262\)-square minors in A19 concern ambient covariant families on the upper observations, a different statement.)''')

add('W9', 'sec-classical.tex',
r'''\item A conditional existence argument for \(C_O\) through eleven slots uses standard perturbative type~II circle amplitudes at sixteen finite radii, their Ward identities and factorization, and Ap\'ery's theorem (NOTE-B-0009-30). It is a construction within those physical inputs, independent of the quantum CJS matching of \S\ref{sec:circle}, and is \stC.''',
r'''\item A conditional existence argument for \(C_O\) through eleven slots, from perturbative type~II circle amplitudes at sixteen finite radii: Prediction~\ref{pred:absolute} below.''')

add('W10', 'sec-classical.tex',
r'''\paragraph{Interim notes since the strategy audit.} \stL\ (interim, as of 19 Nov 16:00Z; to be superseded by REPORT-B-0009)''',
r'''\paragraph{Further results of B-0009 (\S B9.3).} \stL\ (not covered by audit G4a)''')

add('W11', 'sec-classical.tex',
r'''\subsubsection*{Placeholder: outcome of B-0009.}
\noindent\fbox{\parbox{0.95\linewidth}{\small \textbf{[To be completed when REPORT-B-0009 is filed.]} Track B is deciding \(r_9[O]\) in the absolute nine-plane complex through eleven total slots (instruction INSTR-B-0009, issued 19 Nov 08:20Z; latest note NOTE-B-0009-35 at 15:31Z). State here: (a) the precise complex used (B9.1); (b) the verdict, either an exact absolute witness annihilating all plane boundaries, or an explicit plane primitive \(C_O\) with \(s_9C_O=r_9\pi_{11}O\), or undecided; (c) if zero, the degeneration rows \(N_9C_O\) modulo \(N_9\ker s_9\); (d) status (single agent until audited). If the verdict is a nonzero absolute witness, revise \S\ref{sec:torus} and the abstract: cancellation would then be excluded \emph{under the two-torus premises only}.}}''',
r'''\subsubsection*{Outcome of B-0009}
\emph{The complex} (B9.1). Fix a nondegenerate nine-plane \(H\) with orthogonal two-plane \(N\), complexified for rank calculations. Take the zero-mode BV algebra of CJS per unit internal area: every component of the metric (or vielbein), the three-form and the gravitino, the gauge and supersymmetry ghosts, the reducibility tower, the antifields and the source pairs, with all momenta, including those on ghosts and sources, restricted to \(H\). The component BV pairing is integrated per unit area and the cochains are taken modulo nine-dimensional tangential divergences. On these zero modes restriction commutes with the antibracket, so \(s_9=(r_9S_0,-)\) is a differential and \(o=r_9\pi_{11}(S_1,S_2)\) is a closed ghost-one source; the free data and the lower branch \(r_9S_1,r_9S_2\) are kept fixed. A plane cochain has ghost number zero and action weight twenty, is polynomial in the conserved tangential momenta with regular Taylor coefficients in the undifferentiated fields, contains no inverse masses or Gram determinants, may contract indices with the tangential and normal metrics and the other invariant tensors of the connected stabilizer \(\mathrm{Spin}(9)\times\mathrm{Spin}(2)\) (including the oriented area form of \(N\)), and is averaged over the simultaneous reversal of tangent and normal orientations. This realizes Definition~\ref{def:absrel}(1) through eleven total slots. It admits regular plane tensors with no common eleven-dimensional lift.

\emph{Verdict.} Undecided by direct classical computation: neither an absolute witness (a covector \(a\) with \(a\,s_9=0\) and \(a(o)\ne0\)) nor an explicit primitive has been found. Every combination of the released \(262\) observations fails as an absolute separator (item above). An absolute zero follows from perturbative string theory:

\begin{prediction}[absolute nine-plane zero from the type~II circle]\label{pred:absolute}
\stC\ (B9, single agent; NOTE-B-0009-23--30). Assume:
(S1) the tadpole-free perturbative type~II S-matrix of massless zero modes on a flat circle of radius \(r\), at zero flux, exists at sixteen finite nonexceptional radii, with physical Ward identities and unit-normalized tree factorization \cite{Sen2016};
(S2) at fixed \(r\) the gapped string and Kaluza--Klein states admit a low-energy expansion with the usual massless hard/soft decomposition, so that the coefficients of relative weight \(6,12,18\) are local up to ordinary massless tree poles;
(S3) complete physical amplitudes obey the geometric scalar soft identity with flat-background transport after kinematic reduction;
(S4) the lower physical data match the classical branch: the genus-one eight-derivative and genus-two and genus-three fourteen-derivative four-graviton radius profiles \(1+r^{-2}\), \(1+\tfrac53r^{-2}+r^{-4}\), \(1+r^{-6}\) (arXiv:1510.01667, \cite{DGPR2015}, \cite{GomezMafra2013}), the measured six-state normalizations of \S\ref{sec:sixparticle} (whose genus-three identification uses \cite{GreenWen2019}), and the seven- and eight-state flag and transverse uniqueness theorems.
Then there is a rational regular plane cochain \(C_O\) with \(s_9C_O=r_9\pi_{11}O\) through eleven total slots: \(r_9[O]=0\) absolutely.
\end{prediction}

\emph{Argument.} After clearing ordinary mass divisors, the genus-three weight-eighteen Ward and pole equations through ten waves form one finite rational system \(Tx(r)=b(r)\) whose matrix does not depend on \(r\); (S1)--(S2) make it solvable at each radius. By (S3)--(S4) and a constant-coefficient radial pencil at seven waves, \(b(r)\) is a combination of \(r^0\) and fifteen explicit powers between \(r^{-54}\) and \(r^{34}\). A rational filter on the radii \(2(17/16)^j\), \(0\le j\le15\), extracts the constant term, which in common units is \(u+\tfrac{2\zeta(3)}{189}v\), with \(u\) the classical tree data and \(v\) rational. Every rational left-null row of \(T\) kills it, so by Ap\'ery's theorem \(u\in\operatorname{im}T\) over \(\Q\). A depth and local-cohomology argument returns the regular physical contact, arity by arity, to an ordinary polynomial BV cochain; a \(12\times12\) Clifford minor equal to \(128\) removes the rigid Wess--Zumino parameters (NOTE-B-0009-23).

\emph{Status and scope.} This is a conditional prediction of the same kind as Prediction~\ref{pred:circle}, not evidence about \(r_9[O]\): it assumes that perturbative string theory exists with properties (S1)--(S3) and reproduces the classical lower data (S4), and it deduces the classical statement from that. Unlike Prediction~\ref{pred:circle}(3) it uses neither the compact quantum action principle nor a comparison of quantum CJS sources and measures with string theory. Audit G4a checked the arithmetic (filter weights and moments, the list of powers, the ratio \(2/189\)); the pencil exceptions have an independent replay in track B; the return step (NOTE-B-0009-23) and premises (S1)--(S4) were not audited. A single exact absolute witness would refute one of (S1)--(S4) or the return step. An absolute zero is what the two-torus premises permit under cancellation (Corollary~\ref{cor:torusexclusion}); if the prediction is true, the two-torus route cannot exclude cancellation, and the relative detector of Theorem~\ref{thm:detector} remains the discriminating test.

\emph{Degeneration rows} (B9.3; \stL, not audited). Conditional on Prediction~\ref{pred:absolute}, every coordinate of \(N_9C_O\) modulo \(N_9\ker s_9\) is an explicit ratio of determinants of the stacked matrix \([s_9;N_9;1]\); the full-size determinants have not been evaluated. One normalized projection, built from simple poles at external boost weight \(-2\) and zero transverse recoil on a fixed eight-plane, equals \(1\) on every primitive and \(0\) on \(\ker s_9\) (first item above).''',
'Text for the sec:absolute placeholder (G4a.1 deliverable). Needs new bib entries? arXiv:1510.01667 (Basu) is cited by number; add a bib entry Basu2015 if preferred.')

add('W18', 'sec-classical.tex',
r'''The first global fallback, the seven-field system \(J_7u+U_7h=a_7\), has at most 2,234 coordinates and at most 1,472 conditions; it remains undecided because the archived regular Ward primitive was not serialized.''',
r'''The first global fallback, the seven-field system \(J_7u+U_7h=a_7\), remains undecided. Its released size estimate (at most 2,234 coordinates and 1,472 conditions) rests on an archived single-Gram construction with a gap (Remark~\ref{rem:sevenwithdrawn}); a replacement bound \(\dim H^1_{\rm rigid}(7)\le542\) holds under the premises of Proposition~\ref{prop:sevenbounds}.''',
'Supersedes the G3a wording on 2234/1472 for this sentence.')

# ---------------- sec-remains.tex ----------------
add('W12', 'sec-remains.tex',
r'''\item \emph{The absolute nine-plane class of \(O\)} (\S\ref{sec:absolute}). A purely classical computation. An absolute nonzero excludes cancellation under the two-torus premises (Corollary~\ref{cor:torusexclusion}) and falsifies the classical prediction of the circle chain. An absolute zero supplies a plane primitive whose degeneration rows are the cheapest classical input for the detector. In progress (B-0009).''',
r'''\item \emph{The absolute nine-plane class of \(O\)} (\S\ref{sec:absolute}). A purely classical computation, still undecided directly. An absolute nonzero would exclude cancellation under the two-torus premises (Corollary~\ref{cor:torusexclusion}) and would falsify both the classical prediction of the circle chain and Prediction~\ref{pred:absolute}. An absolute zero, which Prediction~\ref{pred:absolute} derives from perturbative type~II premises, would supply a plane primitive whose degeneration rows are the cheapest classical input for the detector; their determinantal formulas are known but have not been evaluated.''')

add('W13', 'sec-remains.tex',
r'''\item \emph{Seven-field completeness} (\S\ref{sec:completeness}). Either a discriminating seven-field read, which would be far cheaper than the detector, or a proof that the seven-field quotient cannot see \([O]\), which moves the first discriminating read to eight or more fields.''',
r'''\item \emph{Seven-field completeness} (\S\ref{sec:completeness}). Either a discriminating seven-field read, which would be far cheaper than the detector, or a proof that the seven-field quotient cannot see \([O]\), which moves the first discriminating read to eight or more fields. Separately, the upper bound of Proposition~\ref{prop:sevenbounds} rests on the unaudited premise (P3); an audit of (P3), or a repaired single-Gram construction, would make it a proved bound.''')

# ---------------- sec-conditional.tex ----------------
add('W14', 'sec-conditional.tex',
r'''This variant uses the one-circle compact QAP, the ordinary string-source identity, geometric matching and the rational form of the lower data, but no rationality of the eleven-dimensional two-loop prescription.''',
r'''This variant uses the one-circle compact QAP, the ordinary string-source identity, geometric matching and the rational form of the lower data, but no rationality of the eleven-dimensional two-loop prescription. A second route to the same classical statement, which uses only perturbative string amplitudes and no compact quantum action principle, is Prediction~\ref{pred:absolute}.''')

# ---------------- app-evidence.tex ----------------
add('W15', 'app-evidence.tex',
r'''Absolute nine-plane (\S\ref{sec:absolute}) & NOTES B-0009-1..35 (interim) & \ev{audit_plane_contact.py}, \ev{audit_plane_span.py}; B9 scripts per note\\''',
r'''Absolute nine-plane (\S\ref{sec:absolute}, Pred.~\ref{pred:absolute}) & \ev{REPORT-B-0009.md}; NOTES B-0009-1..39; audit G4a (\ev{work/audit-paper3-g4a/AUDIT-paper3-g4a.md}) & \ev{audit_plane_contact.py}, \ev{audit_plane_span.py}; \ev{loop/two-loop-B/work/B9_verify.py} (\ev{--replay}); \ev{g4a_b9_checks.py}\\''')

add('W16', 'app-evidence.tex',
r'''Seven-field bounds, fills (Prop.~\ref{prop:sevenbounds}, Thm.~\ref{thm:fill}) & \ev{REPORT-B-0005.md}, \ev{-0006.md}; \ev{REPORT-A-0010.md}, \ev{-0011.md}; audit P7 & \ev{A0011_nine.py}, \ev{A0011_ten.py}; \ev{verify_strategy.py}, \ev{verify_higher_row.py}; \ev{audit_higher_fill.py}\\''',
r'''Seven-field bounds, fills (Prop.~\ref{prop:sevenbounds}, Thm.~\ref{thm:fill}) & \ev{REPORT-B-0005.md}, \ev{-0006.md}, \ev{-0011.md}, \ev{-0012.md}, \ev{ALERT.md}; \ev{work/note9-check/REPORT-note9.md}; \ev{REPORT-A-0010.md}, \ev{-0011.md}; audit P7; audit G4a & \ev{A0011_nine.py}, \ev{A0011_ten.py}; \ev{verify_strategy.py}, \ev{verify_higher_row.py}; \ev{audit_higher_fill.py}; \ev{loop/two-loop-B/work/B11_verify.py}; \ev{g4a_b11_checks.py}, \ev{g4a_dilation.py}\\''')

def main():
    snap, cur, out = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3])
    lines = ['# G4a proposed corrections (generated by scripts/g4a_corrections.py)', '']
    ok = True
    for c in C:
        s = (snap / c['file']).read_text(encoding='utf-8'); k1 = s.count(c['old'])
        cf = cur / c['file']; k2 = cf.read_text(encoding='utf-8').count(c['old']) if cf.exists() else -1
        ok &= (k1 == 1)
        lines += [f"## {c['id']} ({c['file']})" + (f" — {c['note']}" if c['note'] else ''), '',
                  f"Occurrences of Old: snapshot {k1}, current {k2}.", '', 'Old:', '', '```latex', c['old'], '```', '', 'New:', '', '```latex', c['new'], '```', '']
    out.write_text('\n'.join(lines), encoding='utf-8')
    print('all Old strings unique in snapshot:', ok)
    for c in C:
        s = (snap / c['file']).read_text(encoding='utf-8')
        print(c['id'], c['file'], s.count(c['old']), (cur / c['file']).read_text(encoding='utf-8').count(c['old']))
if __name__ == '__main__': main()
