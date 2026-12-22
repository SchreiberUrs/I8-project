# Factor-54 audit

**Current status (2026-11-18 17:47UTC):** the universal quartic compatibility is now certified, with rank202 and determinant1542386070. All40,804 minor entries are independently accounted for, and all202 selected corrected sources are exactly zero. Earlier sections below retain the chronology of necessary tests and partial coverage; their former open-status statements are superseded by this certificate.

Verdict: for the literal nineteen-term integer tensor Z in cubic19.json, unit anomaly requires the physical cubic seven-form term

    h_(1,6)[3] = -(c0^4/24) Z = -Z/98304,   c0=i/8.

The historical displayed coefficient -c0^4/1296 is smaller by 54. This is an export/source normalization mismatch. It is not a conversion between ordinary spinor monomials and divided powers.

## Historical trace

The distributed normalization-history.txt quotes and hashes three original files. The exporter package_certified_descent.py divided each fitted coefficient by 54, while retaining the displayed formula -sum(c_i Z_i)/1296. The source assembly source_candidate.py also selected the divided coefficients but used q.scale=17280. The quartic audit used cmap/320. The numerical ratio 17280/320 is 54, and the independently evaluated source-sensitive witness detects precisely that factor.

The complete original files identified by those hashes were not located in the distributed archives. Therefore the historical trace relies on the released provenance excerpts. The normalization conclusion does not: seven_cubic.py independently contracts the exported tensor and the characteristic source in exact arithmetic.

## Independent witness and physical units

In the stated split-diagonal frame and spinor s=vacuum+mask7, the admissible source-sensitive curl is gamma-traceless and generates a Lorentz orbit fixing s. At vector index 8, after stripping c0^4/6^4,

    quartic derivative = 0,
    characteristic source = 768,
    QZ = 128/9.

Thus the literal cubic coefficient in units c0^4/1296 is -54. Restoring c0^4=1/4096 gives -54/(4096*1296)=-1/98304. Equivalently the physical source read is 1/6912 and -a*(128/9)=1/6912 for a=-1/98304.

All coframe signs are retained: the spinorial derivative of a vector one-form coefficient contributes the minus sign from d(E z). The replay checks the gamma trace, Lorentz-orbit relation, fixed-spinor condition, source inverse and the complete vector identity before reading the nonzero component.

## Additional tests and scope

The new general_orbit.py replay evaluates six independently generated exact orbit fixtures, with flux supports 2, 4, 7, 12, 20 and 40. Three give nonzero source reads; the others are zero controls. The corrected identity

    dquartic - anomaly + 54 QZ = 0

holds in every tested vector component, including fixtures with nonzero F wedge F. The inherited contraction engine bounds its integer-valued binary64 operations below 2^52; all rational conversions and divisions are exact. These are necessary multi-jet tests, not a new universal proof of the quartic seven-form completion.

The replay scripts are lower_descent/seven_cubic.py and general_orbit.py, run through replay/run.py. The latter records full input tensors and component reads in results/general-orbit.json. All computational inputs retain their original hashes. A later external public-paper update is recorded separately in results/public-input-recheck.json; it does not alter the normalization inputs.

## Transport into the lower calculation

All new connecting calculations use the literal Z with coefficient one, record their reduced class coefficient r relative to cstar, and only then restore a=-1/98304. This keeps the factor 54 present throughout both lower lifts. The resulting conversion is u=(a/c0)r=i*r/12288; see normalization-map.md. Rescaling one final torsion monomial without this coupled transport would not determine u.

## Actual first lower lifts

`first_ZQ_factorized.py 1100000 SECTOR` independently evaluates `12 QZ` and solves its first lower lift in all 32 spinor variables on an interior-weight admissible jet. The W, DF, and rho3 sectors have respectively 68312, 77669, and 124546 source coefficients. Their exact lifts have 19251, 19420, and 33093 coefficients. Every tau-substitution passes. This checks the genuine first lift, separately from the twice-differentiated connecting calculation. These are specified-jet identities. The later universal coverage and exact-zero certificates establish this first lift in all three sectors, with dimensions40,88 and31 (results/certified-leading-cubic-first-lift.json). Compatible quartic anomaly completion remains separate.


## Later quartic compatibility evidence

The complete26-dimensional quartic torsion-cycle domain is now certified by676 exact rational minor entries and11 exact membrane identities; the determinant is735559208 modulo2147483629. A20-cycle correction of the compact primitive on F=E0123+E4567 solves all187 training component rows and passes111 additional spinors, for128 exact point checks in total, without refitting. The coefficient vector and graph patterns are in results/quartic20-exact-fit.json. The original eight-coefficient four-point interpolation failed and is retained separately. The independent audit verifies47 hashes and recomputes the character, determinant and training substitution. This supports compatibility on the recorded field fixture; the202-dimensional universal anomaly obstruction is not yet certified zero. The independent three-flux Ward identity passes, and its correction test is running.


## Joint quartic-domain normalization check, 12:40 UTC

The two-field derivative map distinguishes all26 certified free quartic cycles. The compact anomaly residual plus54QZ is exactly in its image on all275 recorded component equations. An independent solve of the enlarged system with26 cycle coefficients and an unknown QZ multiplier has rank27 and uniquely gives54; the augmented rank is also27. This independently forces the same factor while allowing the complete certified quartic-cycle freedom. The20-coefficient correction from the first field alone fails on the second and is preserved. The corrected26 coefficients are in quartic26-two-field-fit.json; the full-system audit is quartic26-two-field-fit-independent-audit.json. Universal202-dimensional source coverage remains open, so this is a necessary normalization and a two-field compatible correction, not a universal anomaly-completion claim.


## Completed universal transport

`results/certified-quartic-anomaly-transport.json` certifies the corrected identity in the complete202-dimensional target. The missing evaluation direction was detected by uniformly sampling raw field-weight monomials; it did not require a change in54 or the26 primitive-correction coefficients. The new field717 has QK=73105408/175,QZ=65536/3 and zero corrected residual. The unchanged201x201 independent replay was extended by403 independently computed entries after all input hashes and the exact550-field prefix were validated. `verify_quartic_cartan_entries.py` also supports a fresh complete40804-entry replay.
