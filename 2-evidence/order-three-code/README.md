# Replaying the third-order obstruction

Run the driver from this directory with Python 3.11 or later and assertions enabled. The portable modes were exercised with Python 3.12, NumPy 2.3.5 and python-flint 0.9.0. The native rebuilds also use the 64-bit Windows .NET Framework C# compiler in the standard Framework64/v4.0.30319 directory, with System.Numerics. The C# sources are included. No project checkout, network connection or precompiled research executable is needed for these commands.

```sh
python -B replay.py hash
python -B replay.py core
```

The core command needs only the Python standard library. The following commands use NumPy or python-flint. In an environment without these dependencies, install them with `python -m pip install numpy==2.3.5 python-flint==0.9.0` on a supported Python version. Run the modes individually. The native integer regenerations take longer than checking their frozen outputs.

| Command after `python -B replay.py` | Inputs and verification | Expected result |
|---|---|---|
| `hash` | Stream every release file in SHA256SUMS and the individual members listed in certificates.zip and audits.zip. | Exit status 0. Checks file integrity. |
| `core` | Form the integer covector from its primitive relations. Multiply it by the 419 relative and eleven lifted columns. Reassemble the 262-entry source from lower sewings and compare with the physical source. Also evaluate the local graph pullback, the soft-output ranks, classification fixtures, strict-plane control, magnetic test and first failed layer. | 430 exact zeros, lower residue 950 modulo 1009, unrestricted three-graph residue 654, soft ranks 4, 6 and 8, first-layer coefficient 1/20736. |
| `physical` | Reconstruct the order-two cut sums, gauge reads and ten-leg mixed and cubic attachment tables from exact wave evaluations. The binary integer files specify frames and sparse attachments. | 360 order-two spin cancellations, 17,136 gauge reads across 102 charts, 262 physical source equalities, 206,194 cubic attachment entries. |
| `kernel` | Replay the character and shear bounds, the affine-jet defect, the restriction and quotient ranks, the rational relative and lift identities, and saturation by actual upper tensors. | Bound and attainment 430. Relative minor 14 modulo 31. Complementary minor 403 and affine-word minor 985 modulo 1009. |
| `marked` | Compute the character and ranks for one marked output, solve for the bare source in that space, and test the unrestricted three-graph combination on the full parent chart. | Upper bound 3813 before soft-output symmetry, 262 rational source equalities, three-graph identity on all 787 parents. |
| `lower` | Recompute the classical Clifford map on eleven axes and its Euler contraction, then the conserving seven-leg Schur multiplicities. Requires NumPy. | Classical determinant −3125/6, 66 Clifford anticommutators, seven-leg dimensions 67, 585, 497, 31. |
| `graphs` | Evaluate each of the 787 unrestricted six-bivector graphs on each of the 787 parent fixtures as an explicit sum over 720 permutations. Requires NumPy. | 619,369 integer entries agree with the interpolation table used by the marked solver. |
| `cold` | Compile and apply the raw physical word and attachment evaluators to the ordinary wave frames. Check the perturbation control as well as the upper and mixed tables. | 65,240 five-leg and 110,840 seven-leg evaluations and both 262-by-787 attachment tables agree. |
| `marked-sample` | Compile the marked readers and regenerate the first parent's 72 words, with all nine distinguished roles. | The first full word-by-role block agrees. |
| `marked-native` | Starting with the parent momenta, polarization labels and word lists, regenerate marked traces, the extra chart tests and the outside-chart evaluations used for the three-graph witness. Requires NumPy, python-flint and the Windows compiler. | All three regenerated tables equal their released integer data, including their labels. |

The driver creates a unique disposable directory and extracts only named members of the relevant packets. To select the parent directory, append `--scratch PATH` to any command. Use an existing writable directory outside the release and allow enough disk space for the selected mode. The driver removes its own directory on exit. Keep Python assertions enabled and use `-B` to avoid writing bytecode. The native readers use checked integer arithmetic and arbitrary-size integers where needed. For the historical Euler-character calculation the driver spells the alternating sign as integer parity in its scratch copy so even negative exponents never produce floating-point signs.

## Locating the inputs

- **The separating row.** Inside certificates.zip open certificates/order3-diagnostics/D2-audit.zip. The member d2-source-only-dual.json contains the oriented 262-entry integer row, primitive relation weights and signed lower contraction. The decimal SHA-256 is `c406634df10698e96a124fabbbd43597836eec2ec05fb922325782b814a839b1`. Hash the ASCII minus sign and all 1328 digits with no whitespace or terminating newline. The reduced binary, its local particular solution and the 419-column relative matrix are in certificates/order3-centered-separation/order3-centered-separation.zip.
- **Physical waves and cuts.** Under certificates/order3-diagnostics, D5-audit.zip contains the eight-leg positive control. ordinary-transfer/D8-ordinary-soft.zip contains the soft and gauge tests. ordinary-transfer/D9-ordinary-ten-wave.zip contains the channel census, raw words, wave frames, lower coefficient vectors, physical daughter values and attachment tables. In this packet d9-fixed-inputs.json.gz records the common ordinary test chart. The strict-plane control has three separate zero sums. Changing only the third plane coefficient produces −65520 on the first test. The physical off-plane obstruction itself is a negative test.
- **The upper domain.** The certificates/order3-H6 directory contains global_bound.py, marked_bound.py, anatomy.py, plane_zero.py and saturation.py. Their receipts distinguish the intrinsic upper bound, affine-jet vanishing and independence. Character reconstruction uses exact modular arithmetic and the size and support bounds in Appendix C. Nonzero modular minors witness lower bounds on characteristic-zero rank. The vanishing of the separator is checked exactly.
- **The output of an equation.** Under order3-onshell, bare_source.py constructs a rational solution if only the directed source equation is imposed. Its common denominator has 862 digits. The soft-root fixtures and character computations account for the additional Einstein identity. marked-native.zip supplies the independent parent fixtures, raw cyclic traces and the small import closure of the wave-frame producer. graph_rows.py evaluates the parent graph polynomials directly.
- **Lower inputs and superspace.** classical.zip contains the classical Clifford and Euler scripts. The seven-leg multiplicities use the nested seven-current packet. The classification and superspace-order3 directories in certificates.zip hold the low-weight and magnetic tests. early_layer.py constructs the spinor-slot coefficient with rational exterior-algebra matrices. The universal statement about flat deformations also uses the classical comparison of generated differential ideals and the saturation and identity arguments in Section 5.
- **Audit trail.** audits.zip contains the preliminary reduced calculation (00) and the five numbered independent project audits (01 through 05). The final member 05-superspace.md covers the local classical comparison on general coefficient superalgebras, the lower-flat comparison, and the corrected quantifier for the obstruction. The archived reports preserve their historical file references. All paths required by the replay driver refer to this release.

The text proves why every admissible ordinary upper tensor enters the finite kernel and why the unprojected Einstein identity restricts a marked output. Those arguments, the standing assumptions about lower orders and the scope of the differential-algebra comparison are part of the theorem. A checksum or a finite collection of wave evaluations alone cannot establish them. SHA256SUMS gives content digests for integrity checking and carries no publication signature.

## Building the paper

From the directory containing main.tex use a TeX distribution with pdfLaTeX, BibTeX, Latin Modern and the packages named in the preamble.

```sh
pdflatex main.tex
bibtex main
pdflatex main.tex
pdflatex main.tex
```

