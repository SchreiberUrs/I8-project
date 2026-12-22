# Reproducing the order-two calculation

Run these commands from the distributed `code` directory. The replay uses CPython 3.12.14 (64 bit), python-flint 0.9.0, NumPy 2.3.5, SymPy 1.14.0 and Node.js 24.22.3. Use a Python environment with assertions enabled. The package name on PyPI is `python-flint`; its import name is `flint`. All ranks and physical contractions used for conclusions are computed over exact rings or by modular minor certificates. Some searches use finite-field pivots and verify their lifts.

```text
python -m pip install python-flint==0.9.0 numpy==2.3.5 sympy==1.14.0
node --version
python -B reproduce.py verify
python -B reproduce.py prepare C:\r17
python -B read_regular_ward.py C:\r17\work\phase2-batch3
python -B reproduce.py check C:\r17
python -B reproduce.py geometry C:\r17
python -B reproduce.py geometry-extra C:\r17
python -B reproduce.py interfaces C:\r17
python -B reproduce.py supplement C:\r17
python -B reproduce.py mixed C:\r17
python -B reproduce.py cartan C:\r17
python -B reproduce.py rigidity C:\r17
python -B reproduce.py ward-smoke C:\r17
python -B reproduce.py ward-full C:\r17
```

Use a fresh, short, writable directory in place of `C:\r17` throughout. On Unix use, for example, `/tmp/r17`. Deep historical filenames require a short root on Windows. Extraction validates the distribution manifest, the native manifest (3,210 logical inputs, 3,105 payloads) and the relocated Clifford input. Each group writes into the extracted copy. Run groups sequentially when using the same copy. The environment sets an isolated replay home and resolves the supplied physical-wave helpers there. The full Ward run uses three pair-cut workers by default, adjustable via `I8_WARD_WORKERS`.

The article selects the coefficient directly on the original tag at the regular point \(z=2\). The standalone reader above opens the angular kernels, eighty sewn triple samples and 120 original-tag pair fragments at that point. It computes A and H separately and prints their negative ratio without opening either fitted column or a comparison value. It can also be pointed at the private directory printed by the full Ward replay after that run has produced the cuts for center 2.

| Command | Reconstruction | Expected result |
|---|---|---|
| `check` | Hashes of selected sources, rebuilt Ward columns from 560 triple and 1,680 pair fragments, stationary interfaces, exact rigidity rows and finite-section controls | At the original tag and regular point 2, A = −517/21797097154560 and H = 517/6539129146368. The final classical-flux read is [1,0] (real, imaginary). |
| `geometry` | Characteristic projection, magnetic current, diagnostic cubic seven-form contractions, unit four-spinor torsion response, classical trace duals and joint mixed-torsion inverse | Anomaly 1/20736 and seven-form range 17i/69984. Body entries (−32,−8) and (768/5,192/5). Cubic read 128/9 against 768 in stripped units; the historical table fails by a factor of 54. The two unit-cochain hook reads are 159514624/99 and −874774528/11. Classical four-form rank at least 11187 on 11264 mixed components. Classical joint rank 11594. |
| `geometry-extra` | Conventional torsion quotient, unrestricted Clifford traces of 32Q, Euclidean and Lorentzian flux particulars, character dimensions and independent lowest odd-slot contractions | Dimension 4719 = 429+4290, all eleven trace pairs agree, and the lowest seven-form kernel is excluded in the stated domain. |
| `interfaces` | The coherent class, contact space, physical one-leg maps and their quotient descent from Clifford tensors | 25 distinct mass covectors and 41 incoming contact columns; reconstructed first-jet operators agree on all 32 parameters. |
| `supplement` | First-order quartet polarizations, five-point exclusion, full coherent assembly and quartic supported and regular complexes | Coherent checks 16+24+16; quartic regular ranks 8,5,0. |
| `mixed` | Producer and independent implementations of mixed cochains, curvature, physical edge and canonical gauge | All six canonical gauge and square checks pass, including rank(dA,dB) = 2. |
| `cartan` | Finite Cartan tableau, regular and supported differentials, primary and secondary maps | Adjacent ranks (47,68) and (33,12); secondary (54/25,0). This 54/25 is a distinct supported cohomology calculation. |
| `rigidity` | Homogeneous cochain dimensions, finite-field minors and independently differentiated seven-factor network | All 16,641 matrix entries agree; determinant 1914888 modulo 8388593. |
| `ward-smoke` | One contracted triple, one actual pair cut and the independent pair oracle, physical contact row, a seven-factor translation | 7,744 compact translation entries. The base pair has last coefficient 19264 and the axis-1 pair has 816433. |
| `ward-full` | Native seven- to fourteen-factor induction and all physical residue columns, angular interpolation and comparisons | Compare A and H as above. The quotient −A/H is 3/10. The changed tag and original-tag derivative separately give 3/10. |

The calculation in Section 3 uses explicit representatives. For the historical cubic discrepancy the shortest separate commands are `python -B seven_cubic.py` and `python -B confirm_signed_witness.py` in the extracted `geometry/lower_descent` directory. The source lines and their original SHA-256 hashes appear in `lower_descent/normalization-history.txt`. The coefficient −1/98304 is necessary on this jet. The unit-cochain torsion response does not supply the missing coefficient of the four-spinor cochain for unit anomaly. To reconstruct its fixed-jet source before substitution run `python -B actual_bosonic_torsion_source.py 83001 --mixed` there and then `python -B torsion_units.py`.

In the extracted `work` directory, `phase2-batch1`, `phase2-batch2` and `phase2-batch3` contain the original entry points and the separate implementations. `superspace-finite-sections` contains the finite-section reader and its example inputs. The `replays` archives retain provenance reports alongside their programs. `native-inputs.zip` contains the native integer and rational inputs at their original logical paths; `wave-helpers.zip` contains the physical-frame modules and their Clifford matrices. SHA256SUMS covers the public source distribution, including the archive bytes. The PDF explains the physical identification and the upper bounds needed to interpret a nonzero minor.
