# FINDING-022: the 10¹⁵ figure — single-agent, unaudited forecasts for a measurement that is not fully constructed; the abstract and §1.1 present it as a found algorithm and a cost

**Severity:** should fix in the body (§1.1, §1.2); the abstract sentences are Urs's to decide.

**Location.**
- Abstract (v4), sentences 7–8: "We found a brute-force algorithm that computes the required anomaly term. We also found that it would take about 10¹⁵ CPU-seconds, about a million times more than a realistic computing budget."
- `src/sec-intro.tex` l. 8 (§1.1 ¶3): "The two-loop paper specified a direct computation of the relevant anomaly term and priced it: the best forecasts are about 10¹⁵ core-seconds, about a million times a realistic computing budget [forecast: two-loop paper, §7 and §9.3]".
- `src/sec-intro.tex` l. 17 (§1.2): "about 1–2×10¹⁵ worker-seconds … against an assumed budget of order 10⁹ … [forecast: §9.3 …]".

**What the record says (public two-loop paper; read by the S3 auditor).**
1. *What is computed.* A measurement of the anomaly's projection on a guaranteed detector row, not "the required anomaly term": §9.7, "No value of 𝒜, or of any of its projections on a discriminating row, has been computed".
2. *Not fully constructed.* §7.10 (`sec-tests.tex` l. 162, 170): "In none of these schedules has the classical dual y been constructed"; "The classical dual y and the matched one-loop subtraction remain open". §9.3: "Some premises are also open: O1 … and O2–O8".
3. *Status of the figures.* §7.10 (l. 145): "All results of this subsection are single-agent results and have not been audited … Every figure is a forecast under a stated algorithm … None is a lower bound, and none is a measured cost of the whole measurement." The table of §9.2 labels them "forecasts: single agent, not audited". Of the two best forecasts, 1.134×10¹⁵ rests on "the unreviewed five-plane premises of Memo 92" (§7.10, "Reading"); the other is 1.798×10¹⁵.
4. *The budget.* "We assume a budget of order 10⁹ worker-seconds … this is an assumption about available resources, not a property of the problem" (§7.10). "Realistic" is the abstract's word; the paper says "assumed".

The note's §1.2 quotes the figure and the paper's label correctly ("forecast"). But neither §1.1 nor §1.2 says that the forecasts are single-agent and unaudited, that they are not lower bounds, or that the measurement still lacks the classical dual and the matched one-loop subtraction. §1.1 also says "a direct computation of the relevant anomaly term", which is more than a projection on one detector row.

**Suggested fix (body).** §1.1 ¶3: "The two-loop paper specified a direct measurement of the anomaly on a guaranteed detector row (its classical dual and matched one-loop subtraction still to be constructed) and priced it: the best forecasts, single-agent and not audited, are about 10¹⁵ core-seconds, about a million times an assumed budget of order 10⁹; they are forecasts for specified implementations, not lower bounds \st{forecast: \cite[§7.10, §9.3]{I8TwoLoop}}." In §1.2, add "(single agent, not audited; the lower value under unreviewed premises)".

**For Urs (abstract).** A wording that stays within the record would be, for example: "We specified a brute-force measurement of the required anomaly term on a detector, and forecast that it would take about 10¹⁵ CPU-seconds, about a million times more than an assumed computing budget."
