# FINDING-002 · The abstract mixes a proved statement, a conditional one and the scope

**Severity: minor.**

**Location.** Note p. 1, abstract.

**What is wrong.**
1. The first sentence gives the *density* a class in H^{0,11}(s_0|d_H). What §3 proves is two things: the body density is a horizontal divergence modulo the classical Euler ideal, and *every proper ordinary local BV lift* has zero class. (This concurs with escape-routes FINDING-003.)
2. One label ("Proved …") covers the whole abstract, including the four-graviton sentence. That sentence is conditional on a release claim (§4 labels it *Conditional*).
3. "The released first-order classification" is ambiguous. The release has a claim named `O1-first-order` (existence, status *proved*, not audited), while the input actually used is `O3-classification` (audited).
4. The category is not stated: formal near the flat vacuum, contractible chart, characteristic zero, formal power series in undifferentiated fields (§2–§3). "Local" alone may be read as polynomial.
5. The result holds uniformly for *every* first-order Bianchi solution with G_4^(1) a local composite, as Souères–Tsimpis assume. Saying so is a strength and pre-empts "which G^(1)?".
6. The non-claims omit global/topological statements (see FINDING-007) and (4.16)–(4.17).

**Evidence.** Note §3 last paragraph; §4 *Conditional* paragraph; `I8/2-evidence/CLAIMS.yaml` entries O1-first-order and O3-classification [checked]; escape-routes `AUDIT-note-4-15.md` / FINDING-003 [read after forming this view].

**Proposed fix (suggested abstract).**

> *Proved in the ordinary component category, formally about the flat vacuum of eleven-dimensional supergravity.* For every first-order solution of the Bianchi identities of the kind Souères and Tsimpis assume, the body density of their Eq. (4.15) equals d_H(a∧H) modulo the classical Euler equations. Here H is the classical Page seven-form, and a is a local three-form whose horizontal derivative is the body electric-flux correction modulo those equations. Consequently every proper ordinary local BV lift of (4.15) has zero class in ghost-number-zero local BV cohomology modulo horizontal divergences. Degree-four characteristic cohomology, verified directly for the classical fields, supplies a, and we give a coefficientwise construction. *Conditional* on the released classification (claim O3-classification), an independent four-graviton test gives the same zero class. *Not claimed:* exactness in the full superspace complex; global or topological statements; the status of (4.8), (4.16)–(4.17) and (4.31)–(4.32).
