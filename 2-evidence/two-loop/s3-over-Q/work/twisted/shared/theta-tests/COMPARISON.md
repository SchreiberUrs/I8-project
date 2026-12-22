# Blind comparison of the theta-graph test cases (controller, 22 Nov 2026, 11:10Z)

- B's commitment: SHA256 of `work/strategy/agent-B/stages/theta-tests-values.json` posted 10:37:26Z = 87f98fd9…bd84. Recomputed by the controller at 11:08Z: **matches**.
- π0's values: `values-pi0.json` (written ~10:39Z; π0 states it read no comparison values or strategy files).

| Case | integral I (B / π0) | D (B / π0) | σ | chart | weight W (B / π0) |
|---|---|---|---|---|---|
| (1,6,6) | 43890264 / 43890264 | 149688 / 149688 | + / + | − / − | 44349609 / 44349609 |
| (3,4,6) | 33074155 / 33074155 | 67038875 / 67038875 | − / − | − / − | 57101108 / 57101108 |
| (4,4,5) | 1595425 / 1595425 | 1475496 / 1475496 | − / − | − / − | 65758657 / 65758657 |

All values modulo 67108859. **Exact agreement on every entry, constant c = 1.** Scalar anchor on (1,6,6): 1/633600 on both sides.

Scope: the integral formula (B: strategy memo; π0: derived from the spectator heat kernel in flat BV gauge) is now independently confirmed on three cases of three shapes. The chart sign is π0's derivation adopted by B after its own path-exchange test, so agreement on it is not independent. The relative sign of the five shapes is not tested by these cases. The README conventions (D = 243 D_Z, normalization) were shared.

## Second round (controller, 12:12Z): shapes (2,5,6) and (3,5,5)

- B's commitment COMMIT-2.txt (11:48:05Z): SHA256 e0c73782…87a4; recomputed by the controller: **matches**. π0's `values-pi0-2.json` written 11:49Z, with inputs SHA256 99b17560…c506 (as committed).

| Case | integral I (B / π0) | D (B / π0) | σ | chart | weight W (B / π0) |
|---|---|---|---|---|---|
| (2,5,6) | 35099083 / 35099083 | 66455675 / 66455675 | + / + | + / + | 38743321 / 38743321 |
| (3,5,5) | 16906481 / 16906481 | 541161 / 541161 | + / + | + / + | 43199253 / 43199253 |

**Exact agreement, same constant c = 1 as in round one.** The integral formula is now independently confirmed on all five shapes with one common normalization. Together with B's skeleton identity (RESPONSE-014: anomaly vanishes on linear vector fields, 16/16, mixing shapes; fails without the chart sign), the relative signs and rational factors of the shapes are tested.
