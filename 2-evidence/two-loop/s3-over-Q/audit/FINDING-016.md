# FINDING-016: "31 conditions" in the text, "32 of 32" in the quoted predictions and readouts — the counting is not explained

**Severity:** minor.

**Location.** Note §4 table, p₃ row (`src/sec-predictions.tex` l. 13): "only the all-plus row passes, 32 of 32"; elsewhere "31 conditions" (abstract, §2.6, §5).

**Evidence (checked).** `package-v1.1/readout.py` l. 63: `c` is fixed at the pivot row `j0` and `ok` counts the rows `k` with `(dA − c·DP)_k ≡ 0` over **all 32** rows, so the pivot row is always counted; "32 of 32" ≡ "all 31 conditions". The frozen readouts (`READOUT-*.txt`), CONTROLLER-GO-P4 and TWISTED-STATUS-ADDENDUM-04 ("passed all 32 conditions") use this count.

**Suggested fix.** In the p₃ row write "only the all-plus row passes (the package prints '32 of 32', counting the pivot row; i.e. all 31 conditions)", or add a footnote at the first use.
