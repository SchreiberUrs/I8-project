"""G4a audit: independent checks of B11 (seven-field bound) finite data.

Read-only on all inputs. Own code (no B11 imports). Python >= 3.10, numpy.
Usage: python3 -I g4a_b11_checks.py <I8-workspace root> <output json>
Checks:
  (1) the five diagonal contact blocks: full column rank mod p (own elimination) and the
      stored selected minors (rows/columns from B11-true-contacts-p.json), at p = 1009, 1013;
  (2) the bound arithmetic (1446, 1188, 653, 535, 542, 537, 1195) and the P3-free fallback;
  (3) exact rational checks of the pointwise separator (lower seed rows annihilated by l,
      hook components and l(Phi_hook) and its residues; released column 0 residues);
  (4) the 220 coupling determinant and the alternating-eliminating combination;
  (5) the 258 symmetric columns: B's doubled values equal 2^28 x the PUBLISHED frame-18001 row.
"""
import json, sys, hashlib
from fractions import Fraction as F
from pathlib import Path
import numpy as np

ROOT = Path(sys.argv[1]); OUT = Path(sys.argv[2])
BW = ROOT / 'loop/two-loop-B/work'
CHI = ROOT / 'work/two-loop/chi9-seven'
res = {'inputs': {}}

def h(p):
    d = hashlib.sha256(Path(p).read_bytes()).hexdigest(); res['inputs'][str(Path(p).relative_to(ROOT))] = d; return d

def rank_mod(A, p):
    M = (np.array(A, dtype=np.int64) % p).copy(); r = 0
    rows, cols = M.shape
    for j in range(cols):
        piv = None
        for i in range(r, rows):
            if M[i, j]:
                piv = i; break
        if piv is None: continue
        M[[r, piv]] = M[[piv, r]]
        M[r] = M[r] * pow(int(M[r, j]), -1, p) % p
        col = M[:, j].copy(); col[r] = 0
        M = (M - col[:, None] * M[r][None, :]) % p
        r += 1
        if r == rows: break
    return r

def det_mod(A, p):
    M = (np.array(A, dtype=np.int64) % p).copy(); n = len(M); d = 1
    for j in range(n):
        piv = next((i for i in range(j, n) if M[i, j]), None)
        if piv is None: return 0
        if piv != j: M[[j, piv]] = M[[piv, j]]; d = -d
        d = d * int(M[j, j]) % p
        inv = pow(int(M[j, j]), -1, p)
        for i in range(j + 1, n):
            if M[i, j]:
                M[i] = (M[i] - M[i, j] * inv % p * M[j]) % p
    return d % p

# (1) contact blocks
blocks = {}
for p in (1009, 1013):
    js = BW / f'B11-true-contacts-{p}.json'; h(js)
    d = json.loads(js.read_bytes())
    npz = BW / d['matrices']; assert h(npz) == d['matrices_sha256']
    mats = np.load(npz)
    out = {}
    for k, b in d['blocks'].items():
        A = mats[k]
        full = rank_mod(A, p)
        sub = A[b['rows']][:, b['columns']]
        dm = det_mod(sub, p)
        out[k] = dict(shape=list(A.shape), full_column_rank=full, ncols=A.shape[1],
                      selected_minor=dm, stored_minor=b['minor_mod_p'], minor_matches=(dm == b['minor_mod_p']))
    blocks[p] = out
    res['frames_' + str(p)] = d['frames']
res['contact_blocks'] = blocks
c1009 = sum(v['full_column_rank'] for v in blocks[1009].values())
c1013 = sum(v['full_column_rank'] for v in blocks[1013].values())
res['contact_rank_sum'] = {1009: c1009, 1013: c1013}

# frames identical between the two primes?  (same source frame files, same added rows?)
d9 = json.loads((BW / 'B11-true-contacts-1009.json').read_bytes())
d3 = json.loads((BW / 'B11-true-contacts-1013.json').read_bytes())
src_same = [a['source'] == b['source'] for a, b in zip(d9['integral_flags'], d3['integral_flags'])]
rows_same = [a['added_isotropic_rows'] == b['added_isotropic_rows'] for a, b in zip(d9['integral_flags'], d3['integral_flags'])]
res['frames_cross_prime'] = dict(n=len(src_same), same_source=sum(src_same), same_added_rows=sum(rows_same))

# integrality / isotropy of one added residual completion (exact): rows Z = L + added rows; check Z J Z^T = 0
ORI = [[0]*14 for _ in range(14)]
for i in range(7):
    ORI[2*i][2*i+1] = 1; ORI[2*i+1][2*i] = -1
iso_ok = 0; iso_n = 0
for fl in d9['integral_flags'][:20]:
    L = json.loads((CHI / 'work/symmetric-contact-block' / fl['source']).read_bytes())['L']
    Z = [list(map(int, r)) for r in L] + [[int(F(x)) for x in r] for r in fl['added_isotropic_rows']]
    ok = all(sum(Z[a][i]*ORI[i][j]*Z[b][j] for i in range(14) for j in range(14) if ORI[i][j]) == 0 for a in range(len(Z)) for b in range(len(Z)))
    iso_n += 1; iso_ok += ok
res['isotropic_completion_exact_first20'] = [iso_ok, iso_n]

# (2) arithmetic
geo = json.loads((BW / 'B11-geometry.json').read_bytes()); h(BW / 'B11-geometry.json')
pr = json.loads((BW / 'B11-value-rank-prior.json').read_bytes()); h(BW / 'B11-value-rank-prior.json')
la = json.loads((BW / 'B11-value-rank-later.json').read_bytes()); h(BW / 'B11-value-rank-later.json')
R = 38 + pr['total'] + la['total']
H, T = geo['leading_high'], geo['leading_two']
J = sum(geo['positive_raw_by_jet'])
C = c1009
res['arithmetic'] = dict(rank_R=R, prior=[38, pr['ranks']], later=la['ranks'], H=H, T=T, J=J,
    dimY_with_P3=H + T - R, C=C, remaining=H + T - R - C, bound_542=H + T - R - C + J,
    quotient_by_L7=H + T - R - C + J - 5, no_contact=H + T - R + J,
    fallback_without_P3=H + T - C + J, fallback_without_P3_and_C=H + T + J)

# (3) separator, exact
sep = json.loads((BW / 'B11-separator.json').read_bytes()); h(BW / 'B11-separator.json')
ell = sep['annihilator']
lower = [[F(x) for x in r] for r in sep['lower_seed_rows']]
res['separator_lower_pairings'] = [str(sum(F(a)*b for a, b in zip(ell, r))) for r in lower]
ph = json.loads((BW / 'B11-physical-hook.json').read_bytes()); h(BW / 'B11-physical-hook.json')
vals = [F(v) for v in ph['values']]
fun = sum(F(a)*v for a, v in zip(ell, vals))
res['physical_hook'] = dict(masks=ph['witness_masks'], functional_recomputed_equals_stored=(fun == F(ph['functional'])),
    functional_nonzero=(fun != 0),
    residues={p: int(fun.numerator * pow(fun.denominator, -1, p) % p) for p in (1009, 1013, 65537)},
    stored_residues=ph['residues'],
    components_mod1009=[int(v.numerator * pow(v.denominator, -1, 1009) % 1009) for v in vals])
# cross-check the witness values against the exact component table (masks inside the (4,4,0,0)/(5,5,1,1) tables)
tab = {}
for occ, dd in ph['exact_components'].items():
    for m, v in dd['values'].items(): tab[int(m)] = F(v)
res['physical_hook']['witness_values_match_component_table'] = [tab.get(m) == v for m, v in zip(ph['witness_masks'], vals)]
# auditor-convention input
hc = sep['exact_witnesses']['B11-hook-components.json']
v2 = [F(x) for x in eval(hc['three_values'])] if isinstance(hc['three_values'], str) else [F(x) for x in hc['three_values']]
f2 = sum(F(a)*v for a, v in zip(ell, v2))
res['auditor_convention_hook'] = dict(functional_equals_stored=(f2 == F(hc['functional'])),
    residue1009=int(f2.numerator * pow(f2.denominator, -1, 1009) % 1009))
rh = json.loads((BW / 'B11-released-hook.json').read_bytes()); h(BW / 'B11-released-hook.json')
f0 = F(rh['exact_selected']['0']['functional'])
res['released_col0'] = dict(nonzero=(f0 != 0), residues={p: int(f0.numerator * pow(f0.denominator, -1, p) % p) for p in (1009, 1013, 65537)},
                            stored=rh['exact_selected']['0']['residues'])
res['released_hook_nonzero_counts'] = rh['nonzero_by_family']
# disjointness of the zero sets at the two primes (each column nonzero at some prime)
z9 = [i for i, v in enumerate(rh['residue_all_columns']['1009']) if v % 1009 == 0]
z3 = [i for i, v in enumerate(rh['residue_all_columns']['1013']) if v % 1013 == 0]
res['released_hook_zero_sets'] = dict(zero1009=z9, zero1013=z3, disjoint=not (set(z9) & set(z3)), ncols=len(rh['residue_all_columns']['1009']))

# (4) couplings
Mx = [[F(x) for x in r] for r in geo['high_220_matrix']]
detM = Mx[0][0]*Mx[1][1] - Mx[0][1]*Mx[1][0]
alt = (Mx[0][0], Mx[1][0]); sym = (Mx[0][1], Mx[1][1])
elim = (alt[1], -alt[0])           # functional killing the alternating column
res['couplings'] = dict(det=str(detM), elim_on_alt=str(elim[0]*alt[0] + elim[1]*alt[1]),
                        elim_on_sym=str(elim[0]*sym[0] + elim[1]*sym[1]))
eac = json.loads((CHI / 'EXACT-ANGULAR-COUPLINGS.json').read_bytes()); h(CHI / 'EXACT-ANGULAR-COUPLINGS.json')
res['archive_couplings_excerpt'] = {k: (v if len(json.dumps(v)) < 300 else 'len>300') for k, v in eac.items()}

# (5) homogeneity: B's doubled values vs PUBLISHED undilated row at frame 18001
hm = json.loads((BW / 'B11-homogeneity.json').read_bytes()); h(BW / 'B11-homogeneity.json')
fr = json.loads((CHI / 'work/symmetric-contact-block/frame-18001.json').read_bytes()); h(CHI / 'work/symmetric-contact-block/frame-18001.json')
und = [int(x) for x in fr['row']]; dbl = [int(x) for x in hm['all_values_at_scale_two']]
res['homogeneity'] = dict(n=len(und), nonzero=sum(1 for x in und if x),
    all_ratio_2_28=all(y == 2**28 * x for x, y in zip(und, dbl)),
    any_ratio_2_24=any(x and y == 2**24 * x for x, y in zip(und, dbl)))

# scalar family: count mass factors per pattern (each pair mass = 4x4 spinor determinant, degree 4)
sc = json.loads((CHI / 'SCALAR-CONTACT-BLOCK.json').read_bytes()); h(CHI / 'SCALAR-CONTACT-BLOCK.json')
res['scalar_pattern_mass_counts'] = sorted({len(p) for p in sc['patterns']})
sy = json.loads((CHI / 'SYMMETRIC-CONTACT-BLOCK.json').read_bytes()); h(CHI / 'SYMMETRIC-CONTACT-BLOCK.json')
res['symmetric_pattern_mass_counts'] = sorted({len(p[3]) for p in sy['patterns']})

OUT.write_text(json.dumps(res, indent=1, default=str))
print(json.dumps({k: v for k, v in res.items() if k != 'inputs'}, indent=1, default=str)[:6000])
