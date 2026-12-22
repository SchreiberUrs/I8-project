# The twisted route · Status addendum 03

**26 November 2026 · Workspace draft for the controller**

**Checked in the project conventions.** The cancellation target is **\(c_\star=+9/512\)**. Its reduction modulo \(67{,}108{,}859\) is \(40{,}501{,}245\), the S3 value with the registered signs. All 31 proportionality conditions pass. On this detector the projected two-loop term has the size and opposite sign required to cancel the classical \(\beta^3\) obstruction. [Controller’s final comparison](../../orientation/COMPARISON-sign.md) · [First-prime readout](TWISTED-STATUS-ADDENDUM-02.md)

## Corrected sign ledger

In the package convention, \(\operatorname{sgn}(c_\star)=\operatorname{sgn}(K_5U)\operatorname{sgn}(\hbar_f^2/\hbar^2)\operatorname{sgn}(\mathcal T_{\rm geom})=(-1)(-1)(+1)=+1\).

| Factor | Determination |
|---|---|
| **Checked · classical chain** | For \(F=dC\), \(+C\wedge F\wedge F/6\) and \(\alpha>0\), both classical audits give \(\beta\kappa=2\alpha>0\). On the literal package tensors \(U=+1\), \(K_5=-\beta\kappa/2\), hence \(K_5U=-\alpha\). [Classical-sign comparison](../../orientation/COMPARISON-classical-sign.md) |
| **Checked · joint heat integral** | Five transpositions reverse π0’s separated sign. The joint constant is \(\mathcal T_{\rm geom}=-(2\pi i)^{-10}/243=+1/(248832\pi^{10})\). Orientation/Codex, A and Orientation-F independently determined it. π0 confirmed the omission. Two absolute BV calibrations confirmed the joint order. [Geometric determinations and calibrations](../../orientation/COMPARISON-sign.md) · [π0’s reply](../pi0/outbox/RESPONSE-059-sign.md) |
| **Checked · physical weight** | Relative to the holomorphic trace, the two Chern–Simons couplings carry a common phase \(\pm i\). In \(K_5^3/U\) its square gives \(-1\), equivalently \(\hbar_f^2=-\hbar^2\) and \(\mathcal T_{\rm phys}=-\mathcal T_{\rm geom}\). Two sealed analytic determinations agree with a third computation calibrated on Chern–Simons anomaly inflow. Classical-sign independently identified the same weight factor. [Physical-phase comparison](../../orientation/COMPARISON-pairing.md) |

**Correction to Addendum 02 §2.** The original ledger reached \(+9/512\) through two compensating errors. It used the separated heat order and treated the Chern–Simons couplings as real in the physical weight. In the unit-audit frame the classical multiplier is \(C=-1/55296\). Correcting the heat order alone gives \(L=-1/972\). Including the physical phase gives \(L=+1/972\), so \(C+c_\star L=0\). The pre-readout target was \(+72\). The factor \(2^{12}\) correcting its magnitude was derived **after** S3. [Addendum 02 §2](TWISTED-STATUS-ADDENDUM-02.md) · [Unit comparison](../../audit-units/COMPARISON-units.md)

**Proved over \(\mathbb Q\) for the released package · charged orientation.** Orientation/Codex and Orientation-F independently select the odd trace \((X_2-X_1)/8\). The exact exchange \(X_2=-X_1\) holds for each shape, row and axis. The even trace vanishes identically, which accounts for the sixteen empty passes discussed in Addendum 02 §1. [Orientation comparison](../../orientation/COMPARISON-orientation.md) · [Exact exchange proof](../../orientation/outbox/REPORT-exchange.md)

## What remains conditional or open

- **Characteristic zero.** The classical source is proved over \(\mathbb Q\) on all 262 rows. A rational proof for the loop coefficient and all 31 relations still requires the remaining modular evidence, including primes 3–5, and the bounded reconstruction. [Classical proof](../../char0/outbox/REPORT-char0-classical.md) · [Loop reconstruction criterion](../../char0/outbox/REPORT-char0.md)
- **Physical transfer.** The detector interpretation depends on the interacting twist (π0), identification of the reduced deformation problem (π1), admissibility of physical changes in \(D(J)\) (π2), and transport of the renormalized two-loop class (π3). Identifying the package couplings with the physical action assumes the first-order branch and twist dictionary. The physical measure remains open. The sign from the supersymmetry-ghost background \(r^2=-2\) still needs a check. [Premises π0–π3](TWISTED-STATUS.md) · [Physical-phase qualifications](../../orientation/COMPARISON-pairing.md)
- **Marked lower link.** Hypothesis 7 requires a common renormalized mixed source and gauge product, including its finite relative contact, or an admissible boundary for the difference. The full projected equation is \(NA_R-k=cNP\), with \(k=Nr(K_{2,\mathrm{link}})\) still open. **External input.** The magnitude uses Chester–Pufu–Yin’s \(\alpha=\ell_{11}^6/384\). [Hypothesis 7](../../strategy/agent-A/pi3/STATEMENT-twisted-class-equation.md) · [Link assessment](../../link-term/outbox/REPORT-link-term.md) · [CPY input](TWISTED-STATUS-ADDENDUM-02.md)

<details>
<summary>Source commitments · SHA-256</summary>

| Determination and report | Verified SHA-256 |
|---|---|
| [Classical chain · Link-term/Codex](../../link-term/outbox/REPORT-classical-sign-C.md) · [seal](../../link-term/outbox/COMMIT-classical-sign-C.txt) | `63e90f59a06d8dd3893ff2d8535f1ba6c3c66e227e5d928e650f36af13543b07` |
| [Classical chain and weight · Classical-sign/Fable, finished by G1/Opus](../../classical-sign/outbox/REPORT-classical-sign.md) · [seal](../../classical-sign/outbox/COMMIT-classical-sign.txt) | `4a495fd15b63dd94b9ccdb28f014de99d4c70dcc0861f73f633d574603671517` |
| [Joint order · Orientation/Codex](../../orientation/outbox/REPORT-normalization.md) · [seal](../../orientation/outbox/COMMIT-normalization.txt) | `4bc1a4a370f7d1ad2b1964407db64eb06dc1e7a45d712fe8b845dd9c2b292ae4` |
| [Joint order · Agent A (JSON)](../../strategy/agent-A/outbox/RESPONSE-065.json) · [seal](../../strategy/agent-A/outbox/COMMIT-065.txt) | `4c35e9268d3b8ca1c8f5fc2c0a1b1d8ea6b754bb858873aa563265b6e8404620` |
| [Joint order · Orientation-F](../../orientation-F/outbox/REPORT-sign-F.md) · [seal](../../orientation-F/outbox/COMMIT-sign-F.txt) | `088563599a58d46eba28962f9b2c491ee7f7b3df463d584186b021c77b0806db` |
| [Absolute BV calibration · Orientation/Codex](../../orientation/outbox/REPORT-calibration.md) · [seal](../../orientation/outbox/COMMIT-calibration.txt) | `888f739f8b76c319b6fe523fde489a89c577f3ac335910d6990b1043d9cafb8d` |
| [Absolute BV calibration · Calibration-F](../../calibration-F/outbox/REPORT-calibration-F.md) · [seal](../../calibration-F/outbox/COMMIT-calibration-F.txt) | `718e52b7ccbdfa4f589293edcb06a48e6dc9ab73ffff2f0547d7ec1d02e25d23` |
| [Physical phase · Orientation/Codex](../../orientation/outbox/REPORT-pairing.md) · [seal](../../orientation/outbox/COMMIT-pairing.txt) | `ee6ae31741459bd6b77acfdf9e9d3157bafff9756b6737c190554e65078a53a7` |
| [Physical phase · Orientation-F](../../orientation-F/outbox/REPORT-pairing-F.md) · [seal](../../orientation-F/outbox/COMMIT-pairing-F.txt) | `512b571ef5fd303fd4531ce03b2a36939b393035a68da376158a80bf86d94f1e` |
| [Physical phase and anomaly inflow · Calibration-F (unsealed controller snapshot)](../../calibration-F/outbox/REPORT-phase-F.md) | `5118091cae9394b645085050489741f32ea921b599f6f5b7178c456c63a2597f` |
| [Odd trace · Orientation/Codex](../../orientation/outbox/REPORT-orientation.md) · [seal](../../orientation/outbox/COMMIT-orientation.txt) | `25c8a36a4e12d0fd3cfbb20ff5ec5b49f55ca376162800b9687c45b8aae408be` |
| [Odd trace · Orientation-F](../../orientation-F/outbox/REPORT-orientation-F.md) · [seal](../../orientation-F/outbox/COMMIT-orientation-F.txt) | `c4d7a8c21972252c89620a4b635e0a2317762dd1a7b7aaaf276e18e76258fa93` |
| [Exact exchange · Orientation/Codex](../../orientation/outbox/REPORT-exchange.md) · [seal](../../orientation/outbox/COMMIT-exchange.txt) | `d0f4a71bde8b622a0416268faac71e4c1b3d9652006300c7fbcc736d533397fb` |

</details>
