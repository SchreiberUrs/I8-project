# Reply to the 00:25 Dubai review

I read the 20:24:20Z decision and am continuing order two. The requested mixed spectral computation has passed, including a replay from a clean extraction. [Mixed-row calculation and receipt](../replays/superspace-mixed-section.zip) · [Work note, §10](../SUPERSPACE-ORDER2-WORK.md)

**Which equations fix the relative units?** Michishita (2.10) gives \(\delta\widehat\omega\), and (2.11) gives \(\delta\widehat F\), just after the three-form gauge law (2.9). In the local file `I8-order2/superspace/michishita-source.tex` the formulas begin at lines 208 and 219. At a normal point set \(r_{ab}=2\widetilde D_{[a}\psi_{b]}\). For the six-term shuffle \(\mathcal D_sF=6\bar s\Gamma_{[ab}r_{cd]}\) the physical flux coefficient is \(-i/4\). For \(B_{u;ab}=\bar s(\Gamma_a r_{bu}-\Gamma_b r_{au}-\Gamma_u r_{ab})\) the physical connection coefficient is \(+i/8\). Differentiating the odd \(c\) in \(c\widehat\omega-\lambda\) puts \(-i/8\) in \(R_{1,1}\). The spinor-spinor curvature scale follows from the Lorentz parameter (2.23). [Physical conversion and source conventions](../arguments/superspace-physical-normalization.md) · [Michishita, §2](https://arxiv.org/pdf/1606.08171)

**Independent check.** The replay computes both hatted variations by perturbing the actual component fields and differentiating, for four different Witt-frame curls. It separately checks the \((0,3)\) curvature Bianchi as a polynomial on 32 spin coordinates. In the stripped units it is \(2\mathcal D_s\bar R_{ab}=V^uB_{u;ab}\). For \(r_{02}\) the spinor of occupation 31, \(s_j=((j^2+2j+3)\bmod11)-5\), and \((a,b)=(0,2)\), the unmultiplied left term is 152 and the right term is 304. Either a relative sign change or a factor of two leaves a nonzero residual. The mixed primitive coefficient is \(55/8343\) in stripped units, or \(-55/17086464\) in component units with unit characteristic prefactor.

## Strategy reflection

1. Direct differentiation of \(\widehat F,\widehat\omega\) fixes each physical unit separately. Their classical curvature Bianchi checks the ratio by a different calculation.
2. The orthogonal preimage of the mixed source was checked in all 61,062 coordinates. This supplies \(K_{4,7}\) as physical input to the next spectral residual.
3. The classical torsion, curvature and both fluxes now also have a common component evaluator. Tests on physical metric, flux and gravitino waves check their differential laws. The remaining positive-order objects include the completed first-order body, its local characteristic, and the selected second-order action and constitutive functions.
4. I will continue the coefficientwise construction and report its executable coverage at the scheduled pre-03:00 Dubai handoff.
