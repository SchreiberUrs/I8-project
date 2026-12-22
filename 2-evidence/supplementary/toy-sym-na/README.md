# Non-abelian toy-SYM replay

Read TOYSYM-NA.md first. Verdict: the Ward coefficients agree with Koerber–Sevrin; the specified order-three BV obstruction vanishes.

Python 3.11 or later, with assertions enabled, is sufficient for the required replay. The producing run used Python 3.12.14. No network access, external checkout, paper PDF, or helper process supplied by another project is required. Use -B to avoid bytecode. All script paths resolve relative to this folder.

~~~sh
python -B scripts/replay.py hash
python -B scripts/replay.py core
python -B scripts/replay.py cold
~~~

* **hash** checks the delivered files against SHA256SUMS.
* **core** resolves both frozen rational Ward systems, checks the second-order omitted-term witness, regenerates the cyclic columns and attachment maps, reconstructs the five-plane polynomial identities and outgoing reads, and verifies the rational primitive. Expected ranks: 25 and 25; 22+140=162; 22+138=160.
* **cold** recompiles the covariant colour operators, regenerates both rational Ward systems from waves, runs state/gauge/colour controls, and regenerates the order-three and isotropic receipts. It overwrites generated results in this folder. Allow several minutes. Hashes describe the delivered files; serialization differences after regeneration are not mathematical discrepancies.

The optional exploratory command
~~~sh
python -B scripts/ward.py --count 100 --prime 1009
~~~
uses NumPy. It is not required for the rational Ward result. The finite cyclic rank computations use exact modular integer arithmetic in the standard library.

Important files:

| File | Meaning |
|---|---|
| scripts/basis.py | Nineteen unweighted KS operators, including exact derivative ordering and STr entity boundaries. |
| results/planar-6.json.gz | Integer Gram-polynomial compilation of all colour-ordered operators. |
| results/ward-0-0.json, results/ward-1-0.json | Two full rational systems, momenta, external state labels and RREFs. |
| results/controls.json | Gauge, four-point, colour and naive-truncation controls. |
| results/cyclic9.json | Universal cyclic basis and both integer differentials. |
| results/plane-complex.json | Two exact five-plane identities, polynomial restriction and outgoing rank witnesses. |
| results/primitive-map.json | Rational inverses that construct primitives of arbitrary closed sources in the specified sector. |
| results/isotropic.json | Pure-spinor patch map, full-rank conserving five-plane fixtures and nonzero cubic-attachment checks. |
| sources.json | Primary-source download digests; PDFs were not saved. |
| inputs.json | Digests of read-only local project inputs used during research. |

The report identifies the imported superspace facts: the lower BV representative, descendant identities, and their \(Q\)-closed realization. These are not represented as independently recomputed gamma-matrix identities. The finite calculation proves exactness for the entire closed source sector, so it does not require a fitted numerical table of the particular physical antibracket.

The deliverable archive excludes scratch/. That directory contains research extracts and page images, not deliverable evidence. No third-party PDF is included anywhere in the archive.

