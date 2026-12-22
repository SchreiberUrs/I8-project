# Characteristic zero on the 262 released tests

**Proved — verdict.** Five distinct package primes above 60,000,000 suffice to recover the 262 rational loop rows for a fixed charged orientation. Five with coverage of each orientation suffice for the full signed read, including an independent test of the orientation relation. The proof reconstructs bounded integers before applying the rational detector. A smaller sufficient modulus may follow from sharper bounds.

**Open — current theorem status.** The registered coefficient $+9/512$ and all 31 loop conditions over the rationals remain open. The first prime supplies both orientations. The second run supplies orientation 2 only and was still running in the controller's state dated 07:26:54 UTC on 26 November. If it completes consistently, three further suitably chosen orientation-2 collections suffice for that read. The two-orientation theorem also needs corresponding orientation-1 coverage or an independent proof of the orientation relation.

**Proved / open — classical source.** There is a separate exact calculation with at most 440,160 seven-leg scalar evaluations after opening the quintic. The internal dual-basis denominator cancels. The finite-field construction of the independently normalized cochains still needs a rational certificate before this calculation can settle the classical identity. The classical check has its own prime, 2,147,483,629.

**Reported — arithmetic sources.** The frozen functions used below are `work/strategy/agent-B/stages/package-v1.1/i8theta.py` (`path_moments`, `x_table`, `s3_placement`) and `theta_kernel.c` (`chain`, `hub`, `tr_rec`, `contract`). `make_detector.py`, `readout.py` and `reconstruct.py` give the detector, sign convention and bounded reconstruction. The historical plans are `CHAR0-PLAN.md` and `POST-S3-PLAN.md`. The second-prime reading uses `work/twisted/shared/PREREGISTRATION-S3-ADDENDUM-05.md`. The classical question is the one-prime entry in `TWISTED-STATUS.md`.

## 1. Rational objects and denominators

**Checked.** All five registered shape signs are positive. Write $X_o$ for the 262-vector obtained by summing shapes at orientation $o$, including the four charged coordinates, Jacobians, Wick signs and chart signs. The two reads are $A=(X_2-X_1)/8$ and $A_2=X_2/4$. The released classical column is $P$. Its 262 entries in the private audit copy have denominator LCM 10 and $\max_r |P_r|=2050952/5$. Their reductions agree with the package's first-prime column.

**Proved.** For path lengths $L_a$, put $m_a=L_a-1$ and $e_a=5-m_a$. Their totals are 10 and 5. All momenta and polarizations in the frozen array and its charged completions are integers. The Jacobian is an integer determinant and its modular elimination computes its residue. The C numerator uses signed integer tensors, addition and multiplication. With $j$ hubs of kind J there are $5-j$ interior J vertices, one Sp or Sm vertex, $j$ degree-two J hubs and $2-j$ degree-one BF hubs. The offset degree is at most $(5-j)+1+2j+(2-j)=8$.

**Proved.** At transported degrees $k_a$, the three path denominators divide $\prod_a(m_a+k_a)!$. In `path_moments` the integer recurrence builds the coefficients of $\prod_{r=1}^{m}(1-Q_r\cdot t)^{-1}$, where $Q_r$ are successive prefix momenta. The only rational multiplier on a coefficient of multi-index $\kappa$ is $\prod_i\kappa_i!/(m+|\kappa|)!$. In `transport` the factorial quotients are integer multinomials. Since $\sum_a k_a\le8$, the three factorials in the denominator have product dividing $18!$ by multinomial integrality.

**Proved.** The Gamma ratios in `x_table` reduce to $E[x^t]=\prod_a(2t_a-1)!!/(2|t|+1)!!$, with $(-1)!!=1$, for $x$ of Dirichlet law $(1/2,1/2,1/2)$. Each $t=e+n+j'$ has $0\le j'\le d$ componentwise and $|n|+|d|\le8$. Thus $|t|\le13$, all denominators divide $27!!$, and the table adds a factor $1/4$. Expanding $(x-1)^d$ uses integer binomials. A simple common denominator for the signed loop row is $32\cdot18!\cdot27!!$. This also clears $P$ and the projections by any integral detector.

**Proved — tighter denominator.** For shape $s$ and total degree $h=0,\ldots,8$, let $F_{s,h}$ be the LCM of $\prod_a(m_a+k_a)!$ over $|k|=h$. Let $T_{s,h}$ be the LCM of the reduced denominators of $E[x^{e+n}(x-1)^d]/4$ over $|n|+|d|=h$. The C transport assigns every offset factor to one path and one $x$ or $x-1$ factor, so both use the same $h$. After multiplication by the Jacobian the denominator divides the reduced denominator of $g_s/(F_{s,h}T_{s,h})$, where $g_s$ is the GCD of the nonzero absolute Jacobians for the shape. The LCM over $h,s$ therefore clears each complete orientation.

**Checked — finite arithmetic for this proof.** `check_bounds.py` enumerates all unordered assignments by shape and evaluates integer determinants by exact fraction-free elimination. Permuting legs inside a path changes only the determinant sign. There are two presentations per orbit, or four when two path lengths agree. On distinct leg labels these orbits are free for the listed shapes. The script counts the frozen valid patterns per designated vector slot. It computes the rational mixed moments recursively using (x_a-1) as a difference. The mass includes $1/4$ and the three simplex volumes.

| Shape | Canonical nonzero placements | Absolute Jacobian | Max patterns per vector slot | Mass | Denominator for $X_o$ at this shape |
|---|---:|---:|---:|---:|---:|
| 166 | 115,200 | 243 | 4 | 1/633600 | 15559084148402995200000 |
| 256 | 230,400 | 243 | 4 | 1/1140480 | 5186361382800998400000 |
| 346 | 230,400 | 243 | 4 | 1/1330560 | 5186361382800998400000 |
| 355 | 184,320 | 243 | 4 | 1/3193344 | 398950875600076800000 |
| 445 | 207,360 | 243 | 4 | 1/3991680 | 199475437800038400000 |

**Proved.** Write $D_X=15559084148402995200000$. Then $D_X X_1$ and $D_X X_2$ are integral. The integer $D=8D_X=124472673187223961600000$ clears both $NA$ and $NP$ for the integral basis below. Likewise $4D_X$ clears $NA_2$ and $NP$. Every package prime is coprime to these denominators. The exact determinant count excludes a prime-dependent loss of a nonzero assignment in the package range.

**Checked — spot checks.** For path legs $(0,6)$, the first two prefix coordinates on the spacing simplex give the integrand $(s_1+2s_2)s_2$. Its integral $1/24+2/12=5/24$ matches the frozen path code at the existing first prime. For shape 256, $E[x_0^4x_1^2(x_0-1)]/4=-1/4290$ matches the Python $x$-table there. These checks use the moment code up to the compiled-kernel section.

## 2. Absolute loop-row bound

**Proved.** Use the positive measures implicit in the two moment routines. On a path, $\bar Q_a=\sum_{r=1}^{m_a}s_r Q_r$ is a convex combination of the prefixes including the zero prefix. Integrating its monomials over the spacing simplex gives the path formula in section 1 by the integer simplex integral. The C multinomial recursion substitutes

$$y_a=(x_a-1)\bar Q_a+x_a\sum_{b\ne a}\bar Q_b.$$

For any fixed prefix $Q$ on path $a$, this gives

$$Q+y_a=(1-x_a)(Q-\bar Q_a)+x_a\bigl(Q+\sum_{b\ne a}\bar Q_b\bigr).$$

The first parenthesis is a convex combination of signed contiguous-subset sums. The second is a convex combination of sums of disjoint prefixes. Hence every internal momentum at any vertex has Euclidean norm at most $K=\max_S\|\sum_{i\in S}h_i\|$, over subsets of the ten legs, including either momentum sign. Enumerating the 1,024 subsets gives $K^2=34$.

**Proved.** For a form leg with momentum $h$ and polarization $a$, the B matrix $ha^t-ah^t$ has operator norm $\|h\wedge a\|$. The J matrix is the skew matrix of $*(h\wedge a\wedge k)$. A simple 3-form in dimension five has a simple 2-form as its dual, so its matrix norm is at most $\|h\wedge a\|K$. The charged vector matrix $kv^t-(v\cdot k)I$ or its transpose has norm at most $2K\|v\|$. A BF hub has Frobenius norm $\sqrt8\|k\|$ by summing $(\delta_{jn}k_i-\delta_{in}k_j)^2$. A J hub has norm $\sqrt{3!}\|k_1\wedge k_2\|$ by the epsilon formula. The final contraction is an inner product of the two hub tensors with the three chain matrices acting in the three slots. Cauchy–Schwarz and submultiplicativity bound one integrand in absolute value by

$$16K^8\|v\|\prod_{\text{nine forms}}\|h\wedge a\|.$$

The exponent eight counts the internal momentum factors in section 1.

**Checked.** On the 262 rows the maximum product of the eight neutral squared areas is 441365760. The squared area is $\|h\|^2\|a\|^2-(h\cdot a)^2$. Multiply this maximum by the charged form's squared area and the charged vector's squared norm. The sum of the four integer ceiling square roots gives $C_1=424317$ and $C_2=247012$. The shape sum of (placement count) times 243 times (maximum pattern count) times (mass) is 648. The mass is $E[x^e]/(4\prod_a m_a!)$.

**Proved.** For every raw entry, $|(X_o)_r|\le16\cdot34^4\cdot648\cdot C_o$. Multiplication by $D_X$ and the triangle inequality for the signed read give the integer bounds below.

| Integer recovered | Maximum absolute value | Bits of twice the bound |
|---|---:|---:|
| $D_X(X_1)_r$ | 91471356191601693609471889322803200000 | 128 |
| $D_X(X_2)_r=(4D_X)(A_2)_r$ | 53249157199923447662626928276275200000 | 127 |
| $DA_r$ | 144720513391525141272098817599078400000 | 128 |

## 3. Height of the coefficient and of all 31 conditions

**Reported / checked.** B's `checks/fixture_exact_flint.py` and its recorded output establish rational rank 230 for the column concatenation $M=[B,\ G\,\mathrm{upper}]$, rank 220 for $B$, and equality of the stored 42-by-11 lift readings $C$ with $\ell G\,\mathrm{upper}$. B's `checks/fixture_detector.py` computes the left kernel of $C$ exactly and writes `checks/fixture-detector.json`. This report uses that rational certificate. It independently checks the values on the private $P$ column and the resulting basis at each frozen package input detector. The 42-by-262 integer $\ell$ is in `archive/Codex/I8-allorder/night-rank4/morning-affine-tests.json.gz`.

**Proved.** For each archived primitive $u_i$, form $n_i=\operatorname{primitive}(u_i\ell)$ by dividing by the positive GCD of all entries. Since $\ell B=0$ and $u_i C=0$, $n_i M=0$ over the rationals. The 32 independent rows span the detector by the rank above. The integer matrix $N=(n_i)$ is fixed across primes. The printed row index of a modular elimination can change its rational meaning when pivots change.

**Checked.** With $v_i=n_i(10P)$ all 32 entries are nonzero. The maximum $\|n_i\|_1$ has 2282 bits and the maximum $|v_i|$ has 2281. Each archived pivot-normalized value $u_i\ell P$ agrees exactly with B's separately stored rational value. At 67108859, 67108837 and 67108819 the integer rows have rank 32, annihilate the stored $M_p$, and give the same readings on $P_p$. These are checks on static inputs.

**Proved.** Put $b=144720513391525141272098817599078400000$ and $a_i=n_i(DA)$. Then $|a_i|\le b\|n_i\|_1<2^{2409}$. For a proportional read choose zero-based row $j=22$ and write $c=a_j/((D/10)v_j)$. After reduction the numerator has at most 2399 bits and the positive denominator at most 2342 bits. This pivot minimizes the larger of its two bounds among these 32 rows using only $P$, the input norms and $b$. If proportionality fails, the formula still defines the pivot ratio.

**Proved.** For each $i\ne j$ put $w_i=\operatorname{primitive}(v_jn_i-v_in_j)$. These 31 rows kill $P$ and are independent because $v_j\ne0$ and the $n_i$ are independent. Their vanishing on $A$ is equivalent to proportionality. Each $r_i=w_i(DA)$ is an integer bounded by $b\|w_i\|_1$. The 31 bit lengths of those bounds in ascending source-row order, omitting $j$, follow.

```
2401 2398 2402 2403 2394 2398 2402 2399 2398 2403 2395 2401 2402 2402 2405 2401
2396 2399 2396 2401 2402 2401 2400 2402 2395 2406 2397 2397 2401 2400 2398
```

**Proved.** Thus $w_iA=r_i/D$ has reduced numerator of at most 2406 bits and denominator at most $D$. The same upper bounds apply to the orientation-2 read with its smaller scaling and magnitude. The five-prime raw-row proof does not depend on the height of this detector basis.

## 4. CRT certificate, coverage and cost

**Proved.** At a good prime take the 262 residues of each registered orientation summed over shapes and multiply by $D_X$. Retain the complete raw `per_shape` arrays. For each orientation take the CRT over distinct primes actually carrying it. If the product is strictly greater than twice its bound in section 2, the centered representative of each residue class is the unique possible integer. This is the signed-integer uniqueness theorem, from divisibility of the difference of two candidates. Divide by the known denominator and apply $N$ exactly. Check all 31 integers and the pivot equation for $9/512$. The method can equally prove a different value or exhibit a failing row.

**Proved.** $60000000^5>2b$, so five such primes cover even the signed-row bound. Six arbitrary distinct package primes above $2^{25}$ also suffice. The exact product inequality decides for intermediate choices. The signed read can use both orientations at the same five primes, or reconstruct each orientation from its own sufficient set and combine over the rationals. A theoretical proof of $N(X_1+X_2)=0$ would also transfer an orientation-2 theorem. A second prime with orientation 2 alone contributes no new orientation-1 residue.

**Checked / conditional.** I checked the saved p1 raw rows after deriving the bounds. The prompt had disclosed the p1 outcome in advance. The saved 262 even sums vanish for each shape. The fixed integral projection gives the registered target there. Zero of 262 raw signed entries equals $(9/512)P$ before projection. The preregistered p2 residue is 22413303. If that prediction passes, Addendum 05 gives a unique candidate of height at most 47453121 from the two scalar residues. That hypothesis on the true height is much stronger than the proved bounds. The magnitude and denominator arguments apply to any fixed choice of shape signs. I used the registered signs and target in the final modular cross-check and the CRT consumer.

**Forecast.** Under the brief's comparison rate of 30 CPU-hours per compatible prime, five orientation-2 collections cost 150 CPU-hours in total, or 90 further CPU-hours after two complete compatible collections. These are scenarios. B's `CHAR0-PLAN.md` gives 27–31 **wall hours** for one orientation with multiple notebook workers. The controller's completed p1 record gives 625.9 summed worker-hours for both orientations. In the package `collect`, these are sums of per-unit elapsed times. For the full equation, one coverage plan after p2 is three fresh two-orientation collections plus orientation 1 at p2. A machine-specific forecast needs separate times for those jobs. All additional runs require the controller's authorization.

**Checked.** The optional consumer in `check_projection.py` accepts `full` or `orientation2` followed by collected JSON paths. It validates prime range, primality, completeness flag, shapes, orientation metadata and raw residues, combines duplicate orientations only when equal, enforces the modulus threshold, and evaluates the rational detector. The controller must verify package manifests and unit coverage for supplied collections. An archived p1-only call failed the coverage threshold. In-memory synthetic collections recovered $9/512$ in both modes and returned the distinct planted coefficient $-1/3$. No new S3 work unit or prime run was started.

## 5. Third-order classical source

**Checked.** The released column $P$ and the independently normalized twisted sewing are the two sides of this comparison. The archived classical file `stages/pi1/third-order-source-262.json` gives both orientations and both sewing terms. Against the private rational release column I verified $(S_1,S_2)=(-4P,+4P)$ on all 262 rows modulo 2147483629. Each sewing term gives $(-2P,+2P)$ there. The rational coefficient identification below remains an independent obligation.

**Proved — exact route.** `s0b_third_order_rows.py` evaluates $B(c_5[5],c_7[5])+B(c_7[7],c_5[3])$, with the brackets indicating form counts. For a split let $t_i=f(F(q,e_i))$ in the internal form slot. Gauge independence gives $q\cdot t=0$. With pivot $p$ and $q_p\ne0$, bilinearity and the dual basis in `cochains.sew` give

$$\sum_i (t_i/q_p)\,g(q_p e_i-q_i e_p)=g(t)-(q\cdot t)\,g(e_p)/q_p=g(t).$$

Here $g$ can be extended polynomially to arbitrary vector testers. Its final argument $t$ is transverse, so the answer is independent of that extension. In the reverse sewing, open the quintic vector slot to the covector with components $g(e_i)$ and evaluate the seven-form tensor once on that potential. Changing the extension adds a multiple of $q$, annihilated by the form tensor. Keep the original shuffle signs and ordering of internal legs.

**Proved.** The two terms have $\binom94=126$ and $\binom96=84$ form splittings with the unique external vector on the prescribed side. Each row has eight charged configurations. Hence a direct finite replay needs at most $262\cdot8\cdot210=440160$ seven-leg evaluations and at most five scalar quintic evaluations per split to open the internal slot. Exact short-circuiting of zero opens is valid. With the cochain coefficients cleared, the replay uses integer determinants, pairings, additions and multiplications. If $d_5,d_7$ clear those coefficients in integer polynomial bases, $d_5d_7 S_o$ is integral. Compare $S_1+4P$ and $S_2-4P$ after multiplying by $\operatorname{lcm}(10,d_5d_7)$.

**Conditional — obtaining the coefficients.** B's `build_c5_c7.py` constructs its cochains over a finite field. A rational lift must identify the same normalized solution. Use explicit rational orbit sums, or lift the coefficients in a fixed such basis, check the Ward equations and the second-order normalization exactly, and certify the ranks fixing the solution. A nonzero modular minor gives an exact independence lower bound. An exact candidate in the kernel gives the complementary upper bound for a one-dimensional ambiguity. For universal cochains the Ward and normalization identities need polynomial identities, a proven determining set, or an existing exact certificate for those same tensors. A finite random evaluation alone proves only the finite system it evaluates. The private files `loop/two-loop-B/work/B9-mixed-native/d9-physical-coefficients-{5,7}.txt` and their word tables offer exact seven-leg candidates. B's sample comparison at the classical prime reported relative signs $+1$ on five forms and $-1$ on seven forms. Matching the rational tensors and normalizations remains a prerequisite for substituting those candidates.

**Conditional — one-prime test.** For the signed classical read $S=(S_2-S_1)/8$, the existing prime suffices if an independent argument establishes $10S$ integral and $\max_r|10S_r|<2143381725$. Then $|10(S_r-P_r)|<2147483629$ because $\max_r|10P_r|=4101904$, while the prime divides that integer. This would certify the signed read. The separate orientation identities have their own differences. More generally, a cleared difference vanishes when the product of its zero-residue primes exceeds its absolute bound. Exact division-free evaluation avoids guessing that bound.

**Reported / forecast / open.** B's `outbox/RESPONSE-017.md` records 8.8 CPU-hours for the modular classical evaluation on all 262 rows. Its seven-leg build logged 1334 seconds and a modular Ward system of 1820 equations, 1180 unknowns and rank 1179. Those timings provide comparison points. Exact coefficient certification, exact sewing wall time and a specific few-prime guarantee remain open. A small timed batch after coefficient certification would supply a defensible extrapolation. No classical all-row exact run was launched.

## Reproduction and scope

**Checked.** The two scripts in the parent `char0` folder use the frozen private workspace inputs. From that directory, on a core available to the controller, the checks used the following commands.

```sh
nice -n 19 taskset -c 0 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B check_bounds.py
nice -n 19 taskset -c 0 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B check_projection.py
```

**Checked.** The following SHA-256 digests identify the private inputs used by the two checkers.

| Private input | SHA-256 |
|---|---|
| released_tests.npy | b0ecf148608f60e0f46c544d3cccb39b337e54c355e6c7f11f1074f5b330eefc |
| morning-affine-tests.json.gz | 1df2491f218c6d0d03001a396a7a3fd64bc87dabf61d20bdae675cddcea75260 |
| fixture-detector.json | 08c9a80b0b864101cebc58f94f2969049c8a23cb437fff636a479bf8255a1801 |
| d9-mixed-result.json | 43c5cbcab5ae4b21580423c0cd0d0bc91894f0fb7bdf0cf9df32f9262cf14cfc |

**Open.** The proposed theorem concerns the registered finite fixture and package arithmetic. The physical link term, measure, transfer assumptions and external Chester–Pufu–Yin input have supplied no evidence to these bounds.

**Checked — verification code.** The SHA-256 digest of `check_bounds.py` is `ced6f254db072ab630c29b633adeff718274d165d440014b0aec6055e4e58901`. The digest of `check_projection.py` is `eaf655f9f0870bc54154465747ab7fae6c9aa605cb94164ccbc538a4754ff359`.
