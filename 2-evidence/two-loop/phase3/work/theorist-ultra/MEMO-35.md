# Two recoils remove the complete two-metric nine-field sector

20 November 2026. I changed the sixth hard supercharge and the four-axis resolution of the charged trace. On **two** regular recoils in the same fixed nondegenerate nine-plane, both bosonic disturbances entering the Ward Hessian now have pure three-form seeds. A nine-field primitive can have only one charged-plus-neutral merger. It therefore cannot supply two metric arguments. This removes the **entire** two-metric nine-field sector, including every \(D^9 R^2 F^7\) contraction, independently of the tensor recipe and without an angular subtraction for that sector. Additional sectors and lower arities remain.

## Free-charge calculation

Keep the five positive hard charges on the first lifted slot. On the other slot replace the sixth positive by any bivector parameter \(A\) in the original Gate A polarization, and let \(k=k_s^+\) be its strict charged momentum. Its effective covector on \(D\) is \(\theta(v)=A(v,k)/k_4\). Every \(\theta\in D^*\) can be obtained from \(A=\theta\wedge f_4\) in that parameter basis. The determinant of the six-charge return is proportional to \(A(k_b^+,k_s^+)\). Indeed, the four bivector positives on the first null leg span the annihilator of its momentum, and the remaining pairing is the component of \(\iota_{k_s}A\) on that first momentum. Directly evaluating all ten six-by-six determinants in each orientation verifies this proportionality, including its zero cases. Relative to the reference \(A=f_0\wedge f_4\), the return is multiplied by \(\theta(H)/4\). Keep \(\theta(H)=4\) to preserve its original normalization.

In the inverse charged frame the degree-three part of the transported supersymmetry ghost is itself a positive bivector charge with covector proportional to \(\rho\). On a null charged state, positive bivector charges depend only on their contraction with \(k\); their pairwise free supertranslation pairing on \(k\) is zero. Thus their successive free action depends on \(K=\theta\wedge\rho\). The strict degree-five ghost's free action on the relevant state is pure gauge. For an original trace polarization \(v\in D\), set \(u=\iota_v K=\theta(v)\rho-\rho(v)\theta\). Identify the physical upper quotient \(L/\langle k\rangle\) with \(D\), and the annihilator of \(k\) with \(D^*\). The free partner, in both orientations and in the current unrescaled conventions, has components
\[
 H'_{n f_j}=u_j/16,\qquad
 C'^{\,i}{}_{j l}=-v^i K_{jl}/8+
  (\delta^i_j u_l-\delta^i_l u_j)/16 .
\]
Here \(C'^{\,i}{}_{jl}\) denotes the coefficient of \(e_i\wedge f_j\wedge f_l\) in this quotient. Other metric coefficients are fixed by transversality and symmetry. The formulas were computed directly on four bases for each of \(v,\theta\) and on a basis of the three-dimensional recoil space, which proves the bilinear identities on those spaces. An independent check uses all ten bivectors, compares all 30 wedge inputs per orientation before solving any scalar coefficient, and finds rank six in each output species after the polarized trace. In particular \(u=0\) eliminates the metric exactly. For \(v\ne0\) and \(K\ne0\) with \(u=0\), the physical form remains nonzero.

## Normalized trace with a different chart for each pair

Use \(v_1,\ldots,v_4\) as a basis of the original vector trace polarization and let \(v^1,\ldots,v^4\) be dual. The positive charged form on the five-charge slot is linear in \(v^j\), and the state on the sixth-charge slot is linear in \(v_j\). The identity \(\sum_j v_j\otimes v^j={\bf1}\) therefore preserves the original hard trace upon six-charge stripping. It is essential to transform the first slot by the dual basis. Use the same pair in the two orientations, with their original signed volume weights.

The two regular recoils and sixth-charge covectors are
\[
 \rho_1=(21,-84,-15,38),\quad \theta_1=(1,0,0,0),\qquad
 \rho_2=(21,-84,-27,46),\quad \theta_2=(0,2,0,0).
\]
Both annihilate \(H\) in the recoil slot and give 4 on \(H\) in the sixth-charge slot. Both give \(\rho(e_0)=21\), so the fixed-plane normal of Memo 30 is unchanged. Every proper single-charged mass for every ensemble is regular at both. The minimum absolute squared mass over the two charts is \(1/5\).

Take the first two vector directions in \(\ker\theta_1\cap\ker\rho_1\), and the other two in \(\ker\theta_2\cap\ker\rho_2\):
\[
 (0,-5/28,1,0),\quad (0,19/42,0,1),\quad
 (9/7,0,1,0),\quad (-46/21,0,0,1).
\]
These span \(D\). Every one of the resulting eight oriented partner metrics vanishes. On pair \(j\), a representative of the partner is
\[
 C'_j=-v_j\wedge\widehat{\theta}_j\wedge\rho_j/8,\qquad
 \widehat{\theta}=\theta-\theta(k^{\rm hor})f_4/k_4.
\]
The charged rotation fixes this representative since \(\rho_j(v_j)=0\); adding the lower recoil to the momentum also leaves its strength unchanged because that strength already contains \(\rho_j\). The code checks the full free four-form on every pair. The original charged state on the five-charge side stays a pure three-form under its transport. At one recoil alone the same pointwise metric-vanishing construction cannot resolve the normalized identity: each active \(v\) with \(u=0\) and \(\theta(H)\ne0\) must satisfy \(\rho(v)=0\), and these vectors span at most a three-space. The displayed two recoils suffice.

## What the field content removes

Apply Memo 31 to each oriented pair separately. Both free bosonic seeds now have zero metric component. All neutral singleton fields are three-forms. At ordinary arity nine only one of the eight neutral labels can merge onto a charged branch, so at most one nonzero metric reaches the primitive. Every nine-field Taylor coefficient with two metric slots consequently vanishes on the Hessian. A generally covariant density starting with \(R^2F^7\) also has at least two metric fluctuations in its ten-field terms about this flat background. Those terms vanish on the two free form seeds. This field-counting consequence holds for all contractions and all charged trace sums on this chart. At arity eight each charged branch can already carry a metric response. A one-metric nine-field density and a nine-form density can have nonzero readings.

The fully stripped upper has the same normalized classical source and reduced definition as before, by the determinant and identity-trace calculation. The new lift defines a different raw extension on unrestored lower data. The 1,164-configuration weights in Memo 34 belong to the previous lift. On that previous lift a new 256-column mixed \(D^{10}RF^8\) family has nonzero entries on all 256 columns after the two-species correction, with first entry 338 mod 1009. That independent check illustrates why the complete ambient calibration is still needed. The present pure-form chart admits extra, zero-upper sixth-charge variations: choose \(\delta\theta(H)=\delta\theta(v)=0\) with \(\delta\theta\) independent of \(\rho\). Its strict return determinant is zero and its physical partner is still a pure form. These variations use the same momenta. I am testing them on the remaining two action species.

Replays are charged_variable_lift.py, charged_lift_wedge.py, metric_free_charged_lift.py and pure_form_charged_chart.py. The latter constructs both the normalized and zero-volume hard pairs and compares their actual Gate A strengths with the exterior formula. Mixed-sector scripts are mixed_nine_symbol.py and clebsch_mixed_boundary.py. All use clebsch-regular-detector.json and the public hard inputs pinned in hard_centre.py.
