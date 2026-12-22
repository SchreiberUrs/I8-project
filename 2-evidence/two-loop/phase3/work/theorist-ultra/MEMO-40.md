# Identical neutral waves reduce the complete upper graph forecast by a factor of 7.5

20 November 2026. For the complete detector of Memo 39, I replaced the labelled-word upper tariff by an exact graph census in which repeated neutral momenta **and their polarizations** are identified. The upper price drops from \(1.645\times10^{15}\) to **\(2.199\times10^{14}\) worker-seconds**. With the same lower support ceiling and tariff the complete forecast drops to **\(3.874\times10^{15}\) worker-seconds**. The lower measurement and shared lower periods now account for 94.3% of that forecast. No two-loop measurement or lower coefficient selection was run.

| Quantity | Forecast or schedule |
|---|---:|
| One isolated upper product, mean over the 2,539 occupations and four axes | **\(1.19\times10^{10}\)** worker-seconds |
| Least and most expensive isolated upper occupations | \(6.57\times10^8\) and \(3.72\times10^{10}\) worker-seconds |
| Upper elementary products in the principal-part schedule | 637,048 |
| Upper graphs with common periods, Fourier currents and local pole subtractions | \(2.199\times10^{14}\) worker-seconds |
| Upper graphs if every scheduled product is fully recomputed in isolation | \(8.389\times10^{15}\) worker-seconds |
| Lower ordinary products | at most 2,746,742 |
| Mean lower graph tariff, A22 compiled schedule | \(1.33\times10^9\) worker-seconds |
| Complete upper and lower support ceiling | **3,383,790 products** |
| Complete graph and period forecast | **\(3.874\times10^{15}\) worker-seconds** |

The mean standalone tariff weights each base product once. The full pencil repeats different tables different numbers of times; the isolated sum in the fourth cost line uses the actual node counts. The graph implementation amortizes its upper to \(3.45\times10^8\) worker-seconds per scheduled product. This includes many upper nodes at which no ten-point graph needs evaluating. In the older, partially calibrated raw schedule, the corresponding small-seed 12,722-product upper costs \(1.307\times10^{14}\). Its complete lower extension at that support remains open.

## The count

Each local insertion has two individually distinguished charged currents and \(n=2,\ldots,8\) neutral singleton forms. The degree screen of A21 retains only the two largest possible numbers of quantum edges. For \(e=n+2\) external marks, the \(E=e+3\) bin puts one mark at each path insertion. The \(E=e+2\) bin either places one mark on a cubic endpoint or puts two at one insertion. Thus there is at most one local pair of indistinguishable neutral slots. A vertex with two identical neutrals carries its actual Bose multiplicity when its common tensor is evaluated.

I computed the permutation cycle index on the surviving neutral slots for every retained physical graph, directed FP graph, grouped three-form bubble and species-blind denominator arrangement. For the physical theta graph the path and endpoint group is \(S_3\times C_2\). For a directed ghost cycle the remaining involution reverses the physical path and exchanges and reverses the two ghost paths. A grouped long path has only its reversal. For each group element I enumerate the allowed lengths, fixed positions of the two distinct hard marks, and the one excess mark if present. Relating the edge species on each path orbit gives an ordinary transfer matrix. If a reversed path cycle has odd length the species word must be palindromic; I count its half and test the middle insertion explicitly. For a pair of neutrals at one vertex I average over the identity and their interchange. The four-neutral physical and two-neutral ghost run screens hold for coloured positions as for individually labelled ones. Removing the grouped short cases from the two other species families gives disjoint graph classes.

For a permutation with neutral-position cycles \(\lambda\), the number of fixed colourings at multiplicities \(r_i\) is the coefficient of \(\prod_i x_i^{r_i}\) in \(\prod_{d\in\lambda}\sum_i x_i^d\). Summing this quantity with the cycle-index coefficients gives the true number of different evaluations. The actual sum still uses the size of each orbit. Bosonic labels of the same colour have identical external data, including after the common rational plane change. When colours are all distinct, the program independently recovers **every one of the 38 released edge/species inventories**, including the denominator caps. A separate direct enumeration puts actual coloured quantum paths into canonical form; in 32 four-mark tests with distinct or repeated neutrals the answers agree word for word in count.

For example, with neutral multiplicities \((3,2,1,1,1)\) and two hard forms, the \(E=12\) bare bin has 479,874,108 physical words, 83,071,920 directed ghosts, 2,149,200 grouped bubbles and 10,124,880 species-blind geometries. The \(E=13\) counts are 543,779,400, 79,873,920, 4,485,600 and 1,745,880. Dividing the labelled physical \(E=12\) count of 5,535,825,120 by \(3!2!\) would give 461,318,760; vertex interchanges and fixed reversed or exchanged paths account for the difference. The exact evaluation counts are independent of the empirical time per graph.

Applying the established A21 per-word and common-period rates yields \(3.653\times10^{13}\) seconds for the bare contacts, \(1.392\times10^{14}\) for the one-neutral mergers, and \(4.416\times10^{13}\) for all other upper insertions. I have preserved the A22 lower allocation and its assumptions. The gap to \(10^9\) worker-seconds remains about 3.9 millionfold. [Track A rates](../../loop/two-loop-A/work/A0021-price-pooled.json) · [Lower schedule](../../loop/two-loop-A/outbox/REPORT-A-0022.md)

[Cycle-index replay](clebsch_colored_words.py) · [Independent enumeration](clebsch_colored_brute.py) · [Cost replay](clebsch_colored_forecast.py). [Cycle indices](clebsch-colored-word-index.json), SHA-256 ca4e9a0c8031c594ccdc31858926e084fac4e3eb01c5f769f7670f669fd60946. [Final cost receipt](clebsch-colored-forecast.json), SHA-256 59798f82409e5df13bdf680170c7dced5ecdcc750738f223570ed362150acb54.

