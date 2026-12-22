# RESPONSE-005 — Higher-order falsification test

**Verdict N (proved for the counting and consistency test).** The order-three rescue does not force a contradiction at orders four, five or six from the stated weights, arities, form gradings or BV consistency identities. There is an explicit local assignment of *formal breaking cochains* which obeys those tests and cancels the curvature on the matched one-parameter branch, component by component. Whether the matched quantum theory supplies those cochains, or any cohomologically equivalent cancellation, remains open. A four-point classification or the released ten-point classical separator does not decide it. FOLLOWUP-006 moves both the undecided and cost-summary deadlines to 05:00Z on 22 November. I return to the cost study after this response.

### 1. Weight, loop and insertion orders — proved

Use the mass-independent matching of paper 3 §3, fixed nonzero \(b\), \(q=(\hbar\kappa_{11}^2)^2\), \(\beta=b(\hbar\kappa_{11}^2)^{2/3}\). Thus \(\beta^3=b^3q\). Adding the relative weights of the loops and vertices gives \(9L+6m=6n\), where \(m=\sum_v j_v\) sums insertion **orders**. Reduction mod 2 in \(3L+2m=2n\) gives \(L=2k,\ m=n-3k\).

| Order | Relative weight | Tree | Two loops | Four loops |
|---|---:|---|---|---|
| 4 | 24 | total order 4 | one \(S_1\) | — |
| 5 | 30 | total order 5 | one \(S_2\), or two \(S_1\) | — |
| 6 | 36 | total order 6 | one order-3 term, \(S_1+S_2\), or three \(S_1\) | pure CJS |

Here \(S_1+S_2\) in the table denotes one insertion of each. The count applies to total loop number, also in products of effective coefficients and subtraction forests. A one-loop functional can enter twice. At total four loops, one-plus-three and two-plus-two pairings are possible. The argument assumes the intervening lower identities, including mixed identities at intermediate powers of \(\hbar^{1/3}\), have been restored when the QAP is used to infer locality. It does not prove that restoration. Classifications that remove an independent local coupling at weight nine do not remove finite nonlocal one-loop terms.

### 2. A local witness for compatibility — proved algebraically

Write \(s=(S_0,\cdot)\) and \(O=(S_1,S_2)\) in the normalization of the question. For the *actual released lower local coefficients*, put
\[
 P=S_0+\beta S_1+\beta^2S_2,\qquad F=\tfrac12(P,P)=\beta^3O+\beta^4 C,
 \qquad C=\tfrac12(S_2,S_2).
\]
Local functionals throughout are taken modulo total derivatives. The equations through order two give the displayed factorization. Jacobi gives \((P,F)=0\). Its four coefficients are
\[
 sO=0,\qquad (S_1,O)=-sC,\qquad (S_1,C)=-(S_2,O),\qquad (S_2,C)=0 .
\]
In particular \((S_1,sX)=-s(S_1,X)\). The proposed Wess–Zumino test at the first inserted order therefore holds for every representative of the assumed order-three class.

At the fixed rescued value \(b=b_*\), give the formal two-loop breaking series the coefficients
\[
 {\cal M}_2(\beta)=-b_*^3(O+\beta C),\qquad {\cal M}_4=0.
\]
The two coefficients have precisely the ghost number, relative weights and insertion *powers* allowed at orders three and four. The two displayed descent identities at orders five and six hold even with higher coefficients zero. Indeed \((P,{\cal M}_2)=0\) and \(F+q{\cal M}_2=0\) on \(\beta^3=b_*^3q\). This equality holds before applying any component projection, including the discrete parities and form selections obeyed by \(S_1,S_2\). It only uses the fixed ray. It makes no assertion about varying \(b\) while the pure CJS anomaly is held fixed.

The example also clarifies the finite order-three ambiguity. For any local higher coefficients \(X_j\) of the proper gradings, set \(P'=P+\sum_{j\ge3}\beta^jX_j\), \(F'=(P',P')/2\). Since \(F'\) starts at \(\beta^3\), \(-b_*^3 F'/\beta^3\) is again a local series with the correct graded coefficients. Its leading representative is \(-b_*^3(O+sX_3)\). Jacobi again supplies its consistency identity. Taking the \(X_j=0\) example already disproves a contradiction deduced from only those algebraic tests. The general identity shows explicitly where changes of representatives enter.

**Physical scope.** These assignments are test objects for the proposed counting argument. The actual coefficient with one insertion is obtained from the \(S_1\)-inserted QAP, with its matching and subtractions. No equality of that graph functional with \(-b_*^3 C\) has been derived. Genuine loop coefficients obey relationships as functionals of the full action that this formal series does not impose. Nor is the actual four-loop coefficient a tunable zero. The witness gives no scheme change, new admissible regulator or physical solution of the quantum master equation.

### 3. The possible arity and sector exclusions — checked

The public length balance at an extremal *tree daughter* is \(2+6j=3E-7\). Hence \(E=2j+3\), giving daughter arities 11, 13 and 15 and the associated candidate Ward reads at 12, 14 and 16 legs. At the familiar order-three read, positivity, simple-pole factorization, charge action and degree exclusion apply to the complete classical daughters. A restored effective coefficient can contain nonlocal loop form factors. Applying the homogeneous tree upper-domain theorem to each quantum term would require a new comparison. Likewise, locality of the first unrestored QAP breaking does not impose locality of all the stationary matrix elements obtained by sewing its insertion to trees.

The arities themselves present no shortage of vertices. For connected graphs, \(\sum_v(k_v-2)=E+2L-2\). Use \(m=n-3\) first-order quartic vertices and cubic CJS vertices at two loops. At \(E=2n+3\) one needs 11 cubics at each order, and at \(E=2n+4\) one needs 12. At order six and four loops one needs 21 or 22 cubics respectively. Such topologies can be formed by grafting trees to a trivalent loop core. The coefficients have normalized momentum degree \(2+6n=26,32,38\). These are incidence and degree statements. A projected ghost-number-one graph may have a zero numerator or cancel with a forest term. A count of form slots cannot settle that signed sum. In particular the algebraic witness uses the very same form content as the classical curvature in every component.

**Classical lower choices.** In \(\beta\) units let \(T_j\) denote local higher coefficients on the matched branch. Omitting the new \(sT_n\), the classical rows are respectively
\[
 (S_1,T_3)+C,\qquad (S_1,T_4)+(S_2,T_3),\qquad
 (S_1,T_5)+(S_2,T_4)+\tfrac12(T_3,T_3).
\]
At fixed breaking representatives the difference of two local order-three fills is \(s\)-closed, subject to matching. Under \(T_3\mapsto T_3+H_3\) the order-four row changes by \((S_1,H_3)\). A new local counterterm at order \(n\) changes the full row by \(sT_n\). Successive tests must take a compatible sequence of fillings and the full quantum rows before passing to the local \(H^1\) quotient. A single nonzero bracket, or one failed choice of \(T_3\), is insufficient.

### 4. Scope of the existing classifications — checked

The order-two paper fixes the \(D^6R^4\) four-wave coefficient at \(3/10\) and gives the complete second-order lift. The order-three paper's length and sewing arguments remove the specified low-weight homogeneous starts and identify balanced **tree** cuts. The released rank/annihilator detects the fixed order-three classical source modulo the entire admissible classical upper at its own weight. None of these computations gives the image of a two-loop inserted breaking at weights 24, 30 or 36. The order-three argument cannot simply be iterated with a classical \(T_3\) solving the pure tree equation, since that is precisely the equation that is obstructed.

The archived order-six deepest-cut result provides a primitive for each indicated elementary \(R^4,D^6R^4\) quartet product with cubic spectators, leaving compatibility on intersecting cuts open. The finite-length grade-six claim concerns a particular positive-jet five-cochain problem. The sewn-Hessian result assumes its marked transverse chart and its classical factorization. The November 15 handoff records the stationary \(H^{12}\) vanishing range \(N\ge6n-7\) under its comparisons, the withdrawn \(N=16\) middle target, and the missing global transfer. A vanishing target also cannot establish a compulsory nonzero quantum residual. The release marks the historical rank-five strategy conditional and superseded. The proved isotropic-support claim locates a possible rigid class without fixing its coefficient. No item in these records supplies the higher physical annihilator.

**What would change the verdict.** At order four the first missing object is the projected *one-insertion* two-loop breaking, modulo the allowed variation \((S_1,H_3)\) and new boundaries, in the common matched coordinates. A sector exclusion needs a theorem killing its image there and a nonzero compulsory classical projection for every admissible fill. Orders five and six additionally require the compatible earlier fills, the two- and three-insertion orders and, at six, the four-loop image. These are statements about dynamics or a stronger cohomology comparison. The count does not show that the entire physical target is spanned. The order-three measurement retains its independent value.

**Sources and replay.** Public release, order-two main theorem and component construction, order-three `length.tex` and `sewing.tex`, and `2-evidence/CLAIMS.yaml` (O3-theorem-I, H-isotropic-support, H-rank-five-strategy). Workspace, paper 3 §§3 and 9–10, `I8-final-HANDOFF-20261115T105912Z.md`, the archive's `111918Z-order-six-deep-cut-bound`, and in-place ZIP records `200504Z-finite-length-uniform-obstruction` and `032523Z-actual-extremal-sewn-Hessian`. The private replay `falsify/check_orders.py` verifies all four Jacobi coefficient identities in the suspended free word algebra and enumerates the incidences in `falsify/counting-check.json`. No quantum integral was evaluated.
