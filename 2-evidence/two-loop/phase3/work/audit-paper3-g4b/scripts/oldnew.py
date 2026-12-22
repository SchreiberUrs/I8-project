# -*- coding: utf-8 -*-
"""G4b audit: proposed Old/New replacements for paper 3 (work/paper3/src/).
Each Old must occur exactly once in the named file (checked by check_oldnew.py against the snapshot and the live file)."""

OLDNEW = [
dict(id="ON1", file="main.tex", where="Abstract",
old=r"""A complete measurement on the guaranteed detector was constructed and priced: with the specified methods it is out of reach by many orders of magnitude.""",
new=r"""A complete measurement on the guaranteed detector was constructed and priced: with the specified methods it is out of reach by many orders of magnitude. A later calibration through a compatible plane primitive reduces the detector's support to about six million complete physical readings, but the matched two-loop cost of each reading keeps the forecast far beyond a feasible budget; no surveyed pure-spinor or worldline construction supplies a Ward-preserving two-loop scheme.""",
why="A19/A20 support reduction and A16/A17 survey are not in the draft; both are single-agent results (audited here with corrections)."),

dict(id="ON2", file="sec-intro.tex", where="Sec. 1.2, item 4 (anomaly side)",
old=r"""A strict eleven-dimensional Schwinger identity reduces the breaking further.""",
new=r"""A strict eleven-dimensional Schwinger identity reduces the breaking further. No surveyed pure-spinor or worldline construction supplies a matched two-loop Ward-preserving scheme; in the pure-spinor treatment the isolated cone tip and the isolated Cartan face can be controlled, and the open question sits at their joint corner (\S\ref{sec:purespinor}).""",
why="A16/A17."),

dict(id="ON3", file="sec-intro.tex", where="Sec. 1.2, item 6 (cost)",
old=r"""The guaranteed eleven-dimensional measurement was constructed exactly and priced. With the specified methods it is out of reach. A bounded attempt at a structural shortcut is running.""",
new=r"""The guaranteed eleven-dimensional measurement was constructed exactly and priced. With the specified methods it is out of reach. A calibration through a compatible plane primitive reduces its support to at most 6,182,817 complete physical readings; the forecast cost (about \(10^{19}\) worker-seconds in A20) is then dominated by the matched two-loop cost of each reading (\S\ref{sec:support}). A Hamiltonian form of the row needs only the anomaly in the nilpotency of the BRST charge (\S\ref{sec:hamiltonian}).""",
why="A18-A20, B15-B18. The clause on the A13 shortcut ('is running') is out of date; its replacement belongs to the A-0013 audit (G3b) and is omitted here."),

dict(id="ON4", file="sec-intro.tex", where="Sec. 1.4 What is not claimed",
old=r"""The cost figures in \S\ref{sec:price} are extrapolations of specified implementations, not lower bounds.""",
new=r"""The cost figures in \S\S\ref{sec:price} and~\ref{sec:support} are extrapolations of specified implementations, not lower bounds; the support counts of \S\ref{sec:support} are ceilings or floors in stated probe dictionaries, not the minimum support of a detector.""",
why="B15-B17 lower bounds and A20 ceilings live in different dictionaries."),

dict(id="ON5", file="sec-intro.tex", where="Status table: append rows after row 27",
old=r"""27 & Six-particle falsification test of two lower identifications passed; normalization \(3/16384\) & \ref{sec:sixparticle} & single fresh agent, replayed on the device; unaudited & \ev{work/six-particle-check/}\\""",
new=r"""27 & Six-particle falsification test of two lower identifications passed; normalization \(3/16384\) & \ref{sec:sixparticle} & single fresh agent, replayed on the device; unaudited & \ev{work/six-particle-check/}\\
28 & No surveyed construction gives a matched Ward-preserving two-loop scheme; isolated cone tip zero; isolated Cartan face removable by one common cyclic subtraction; joint corner open & \ref{sec:purespinor} & single agent (A16, A17); audit G4b: verified with corrections (finite model and trace data reproduced) & \ev{REPORT-A-0016.md}, \ev{-0017.md}\\
29 & Hamiltonian detecting row; charge-only necessary test; bare cubic upper read zero & \ref{sec:hamiltonian} & single agent (A18); audit G4b: verified with corrections & \ev{REPORT-A-0018.md}\\
30 & Background-field formula; adapted Killing backgrounds carry 153 of 2,916 neutral components & \ref{sec:measure} & single agent (B10); audit G4b: count reproduced for generic hard directions & \ev{REPORT-B-0010.md}\\
31 & Charged-cycle extension of the torus argument fails; string-free one-circle test \(\Psi\mathcal J(U_{10}-cV_0)=-b^3\) & \ref{sec:torus}, \ref{sec:falsification} & conditional; single agent (B13, B14); audit G4b: modular and character algebra verified & \ev{REPORT-B-0013.md}, \ev{-0014.md}\\
32 & Detector support at most 3,432,993 lower and 2,749,824 upper complete physical readings; forecast \(1.23\times10^{19}\) worker-seconds & \ref{sec:support} & single agent (A19, A20), reproduced by track B (B18); audit G4b: argument and arithmetic verified, characters not replayed & \ev{REPORT-A-0019.md}, \ev{-0020.md}, \ev{REPORT-B-0018.md}\\
33 & Dictionary-specific lower bounds on detector support (\(\ge1.83\times10^{14}\) raw off-shell; \(\ge291\) generic physical) & \ref{sec:support} & single agent (B15--B17); audit G4b: arithmetic and reconciliation verified & \ev{REPORT-B-0015.md}\\""",
why="New results of 19-20 Nov."),

dict(id="ON6", file="sec-setting.tex", where="Sec. 2.5 Sources and evidence",
old=r"""Results of the two loop tracks are cited as A1--A12 and B1--B8 for the reports""",
new=r"""Results of the two loop tracks are cited as A1--A20 and B1--B18 for the reports""",
why="Reports through A-0020 and B-0018 are now cited."),

dict(id="ON7", file="sec-equation.tex", where="Remark rem:wardPreserving, last sentence",
old=r"""None of dimensional reduction, unitarity-based constructions or the pure-spinor formulation currently supplies the restoration proof required for an exactly supersymmetric scheme of pure CJS (A1, \S A2.0).""",
new=r"""None of dimensional reduction, unitarity-based constructions or the pure-spinor formulation currently supplies the restoration proof required for an exactly supersymmetric scheme of pure CJS (A1, \S A2.0). A survey of the pure-spinor and worldline constructions (\S\ref{sec:purespinor}) confirms this and locates the open step: the Cederwall--Karlsson prescription leaves the ordinary loop momenta under a cutoff, and no identity is known for the joint Cartan/apex/short-time corner of its regulated operator algebra.""",
why="A16/A17; CK 1212.5175 text after (3.13) checked."),

dict(id="ON8", file="sec-tests.tex", where="End of Sec. 7.3 (measure): append two paragraphs",
old=r"""removes 7,296,065,280 oriented physical and Faddeev--Popov words on the screened upper before any period integration; other graphs are still required.""",
new=r"""removes 7,296,065,280 oriented physical and Faddeev--Popov words on the screened upper before any period integration; other graphs are still required.

\paragraph{Background-field evaluation.} \stL\ (B10; the protected-span count was reproduced in audit G4b) Under the S3 comparison the normal-Wick primitive can be supplied by a background functional: \(f(Z)=(f\,s_9R_0)\,D_0\mathcal B_\perp\), where \(D_0\) takes the simple pole at boost weight \(-2\) on an eight-plane, \(R_0\) is any rational right inverse on its image, and \(\mathcal B_\perp\) is built from the off-diagonal Green kernels of the full gauge-fixed Hessian on an exact neutral eight-wave background, contracted with both differentiated cubic endpoints. The construction reproduces the Route~U polynomial of \S\ref{sec:pole} and the strict Schwinger residue on 22,784 tensor coefficients. The neutral physical kernels took 26.8--46.1 worker-seconds per sampled upper fixture; the charged two-loop contraction and the original lower subtraction were not brought to a feasible price (forecasts of \(10^{52}\)--\(10^{56}\) worker-seconds for the complete original schedule, extrapolated). Backgrounds adapted to the detector spinor do not help: at the actual hard momenta they carry only 153 of the 2,916 Bose-symmetrized neutral polarization components (octics in four variables vanishing at two double and four simple points: \(165-12=153\)), and explicit local actions vanish on the whole adapted family but not on the read.""",
why="B10."),

dict(id="ON9", file="sec-conditional.tex", where="Sec. 8.2 after the torus proof",
old=r"""No string input enters Theorem~\ref{thm:torus}.""",
new=r"""No string input enters Theorem~\ref{thm:torus}. A proposed extension of the argument to a charged torus cycle, intended to reach the ten-plane, fails \stL\ (B13; modular part verified in audit G4b): continuous rerouting along the mark forces a Haar, that is decompactified, measure in that direction; finite commutative Frobenius twists lose the jet because the handle element squares to zero on every nonreduced summand; and the marked modular average differs from the unmarked one by a cusp term. In the full Epstein normalization the continued marked mean is \(2\pi^3\zeta(3)/405\) for Wilson weights \((6,12)\), where the unmarked mean is zero, and has a simple pole with residue \(-4\pi^3/9\) for \((8,10)\). Theorem~\ref{thm:torus} uses the unmarked mean and is not affected.""",
why="B13."),

dict(id="ON10", file="sec-conditional.tex", where="Sec. 8.4 falsification test 3",
old=r"""\item \emph{Massless IIA insertion on the protected row.} \(\Phi\mathcal J(V_{10,2})\ne-b^3\Phi(O_H)\) in a matched ordinary prescription would falsify the signed protected prediction. Its loop integrals have the single radial residue \(1/[24(4\pi)^5]\); one eleven-label resolvent costs at most 133,694 subset joins before tensors. Not attempted.""",
new=r"""\item \emph{Inserted one-loop test on the protected row.} \(\Phi\mathcal J(V_{10,2})\ne-b^3\Phi(O_H)\) in a matched ordinary prescription would falsify the signed protected prediction. Its loop integrals have the single radial residue \(1/[24(4\pi)^5]\); one eleven-label resolvent costs at most 133,694 subset joins before tensors. A string-free variant \stC\ (B13, B14; algebra checked in audit G4b) replaces the massless IIA insertion by the hard Kaluza--Klein one-loop CJS insertion \(U_{10}\) and the constant-radion row \(\Psi=\tfrac14\Phi\,\pi_{11}(G+5/2)\). The classical radion characters are \(3/2\) on \(O_H\) and on \(U_{10}\) and \(-5/2\) on the tree-level sphere \(V_0\), so \(\Psi(O_H)=1\), \(\Psi\mathcal J(V_0)=0\) and \(\Psi\mathcal J(U_{10}-cV_0)=\Phi\mathcal J(U_{10})\). Under the compact quantum action principle on the circle, the full one-loop matching of \S\ref{sec:setting} and common lower transport, which identify the restricted pure breaking with \(\mathcal J(U_{10})\) modulo boundaries and brackets of separately closed lower interactions, cancellation requires \(\Phi\mathcal J(U_{10})=-b^3\). This variant avoids the quantum string-to-ordinary identification that the strategy audit judged a gap (P6) and the string/radius premise of NOTE-B-0009-30; it still uses the compact quantum action principle and, for the subtracted form, a classical tree-level sphere input. Calibrating \(\Phi\) is the obstacle: a sufficient lower library has \(4.24\times10^{23}\) readings through ten slots (a sufficient design, not a minimum), and a twelve-label marked resolvent needs 431,168 subset joins. Not attempted.""",
why="B13/B14; premise table checked."),

dict(id="ON11", file="sec-remains.tex", where="Sec. 9 item 2",
old=r"""\item \emph{The eleven-dimensional measurement on the guaranteed detector} (\S\ref{sec:measure}). The row exists (Theorem~\ref{thm:detector}) and has been constructed explicitly at one momentum point (Computation~\ref{comp:B8A12}). The direct measurement is priced out of reach (Computation~\ref{comp:price}). A target-specific sparse calibration or a family-summing identity might change this (\S\ref{sec:shortcut}).""",
new=r"""\item \emph{The eleven-dimensional measurement on the guaranteed detector} (\S\S\ref{sec:measure}--\ref{sec:support}). The row exists (Theorem~\ref{thm:detector}) and has been constructed explicitly at one momentum point (Computation~\ref{comp:B8A12}). The direct measurement is priced out of reach (Computation~\ref{comp:price}). A calibration through a compatible plane primitive reduces the support to at most 6,182,817 complete physical readings (Proposition~\ref{prop:primitivecal}), but the forecast cost (about \(1.2\times10^{19}\) worker-seconds in A20) is dominated by the matched two-loop cost of each lower reading. Identities that sum whole graph families for that per-reading cost are the remaining lever. This calibration is read on the unmarked normal-Wick primitive, which needs an ordinary CJS source audit before any measurement made with it can be interpreted.""",
why="A19/A20."),

dict(id="ON12", file="sec-remains.tex", where="Sec. 9 item 6",
old=r"""\item \emph{Falsification tests of the conditional chain} (\S\ref{sec:falsification}): the massless IIA insertion on the protected row and a direct test of the torus prediction.""",
new=r"""\item \emph{Falsification tests of the conditional chain} (\S\ref{sec:falsification}): the massless IIA insertion on the protected row or its string-free one-circle variant, both of which first need a calibrated protected row, and a direct test of the torus prediction.""",
why="B13/B14."),

dict(id="ON13", file="sec-remains.tex", where="Sec. 9 item 7: insert a new item before it",
old=r"""\item \emph{Independent audits} of all unaudited results in the table of \S\ref{sec:statusTable}, and human expert review of everything.""",
new=r"""\item \emph{The pure-spinor corner} (\S\ref{sec:purespinor}). A source-complete local primitive for the joint Cartan/apex/short-time corner of the pure-spinor prescription, with full one-loop matching, would give a Ward-preserving scheme and exclude cancellation; a single certified nonzero value of a boundary-annihilating functional on its matched Ward-face sum would rule such a scheme out.
\item \emph{Independent audits} of all unaudited results in the table of \S\ref{sec:statusTable}, and human expert review of everything.""",
why="A16.3/A17."),

dict(id="ON14", file="app-evidence.tex", where="Evidence map: append rows after the Cost row",
old=r"""Cost (\S\ref{sec:tests}) & \ev{REPORT-A-0006.md} to \ev{-0009.md}; \ev{REPORT-A-0012.md} \S A12.3 & \ev{A0012-price.json}, \ev{A0012-grouped-price.json}\\""",
new=r"""Cost (\S\ref{sec:tests}) & \ev{REPORT-A-0006.md} to \ev{-0009.md}; \ev{REPORT-A-0012.md} \S A12.3 & \ev{A0012-price.json}, \ev{A0012-grouped-price.json}\\
Pure-spinor route (Prop.~\ref{prop:purespinor}) & \ev{REPORT-A-0016.md}, \ev{-0017.md}; NOTES A-0016-2..6, A-0017-1..9; audit G4b & \ev{A0016_verify.py replay}, \ev{A0017_verify.py replay}; G4b \ev{pure_spinor.py}, \ev{cartan_invariants.py}, \ev{spinor_geometry.py}\\
Hamiltonian row (Prop.~\ref{prop:hamiltonian}) & \ev{REPORT-A-0018.md}; NOTES A-0018-1..8; audit G4b & \ev{A0018_verify.py replay}; G4b \ev{misc_checks.py}\\
Background field (\S\ref{sec:measure}) & \ev{REPORT-B-0010.md}; NOTE-B-0010-17 & \ev{B10_verify.py --replay}; G4b \ev{protected_span.py}\\
Charged-cycle failure, one-circle test (\S\ref{sec:torus}, \S\ref{sec:falsification}) & \ev{REPORT-B-0013.md}, \ev{-0014.md}; \ev{B14-premises.md} & \ev{B13_replay.py}, \ev{B14_replay.py}; G4b \ev{modular_check.py}\\
Detector support (\S\ref{sec:support}) & \ev{REPORT-A-0019.md}, \ev{-0020.md}; \ev{REPORT-B-0015.md} to \ev{-0018.md}; audit G4b & \ev{A0019_verify.py}, \ev{A0020_verify.py}, \ev{B15_replay.py}, \ev{B18_replay.py}; G4b \ev{ledger.py}\\""",
why="Evidence for the new material."),

dict(id="ON15", file="app-audits.tex", where="Sec. C.3 Other checks: append an item",
old=r"""\item \emph{Order-two explicit coefficients.} Released separately and audited; not used here except through the released order-two paper.""",
new=r"""\item \emph{Order-two explicit coefficients.} Released separately and audited; not used here except through the released order-two paper.
\item \emph{Audit G4b (overnight routes, 19--20 November).} An independent AI auditor checked A16--A20, B10, B13--B18: verdicts (b) for all four groups, with corrections recorded in \ev{work/audit-paper3-g4b/AUDIT-paper3-g4b.md}. It independently reproduced the Artinian Hilbert vector and Gorenstein pairing of the finite free model, the Cartan trace data, the protected-span count \(153\), the modular cusp terms of B13 and the arithmetic of all support and price ledgers; it did not replay the character computations behind the capacity tables or any quantum benchmark.""",
why="Record of this audit."),

dict(id="ON16", file="sec-provenance.tex", where="Provenance, first paragraph",
old=r"""The investigation was run between 18 and 19 November 2026 as a supervised loop with two worker tracks""",
new=r"""The investigation was run between 18 and 20 November 2026 (overnight from 19 November under steering delegated to the controller) as a supervised loop with two worker tracks""",
why="A16-A20, B10-B18 were produced overnight 19-20 Nov under delegated steering (STEERING 19:05Z)."),
]
