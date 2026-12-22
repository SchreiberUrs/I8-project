"""Track D, INSTR-D-0006 (D6.1). Exact numerator generator for the gravitino-Pauli piece [P1P2] (and [P1P1] for cross-checks),
evaluated with the compiled Clifford-basis (tau-space) kernel d6_fast.fast_p1p2_tau, interpolated directly in the Gram variables
(u1,u2,x11,x12,x21,x22,c11,c12,c22) on the weighted lower set |alpha| + 2|beta| <= d (d6_gram; 7330 / 1732 / 300 points at d = 8 / 6 / 4).
Mod two primes -> symmetric CRT -> verification against fresh direct evaluations mod a third prime at 64 random points
(32 Gram-realised points with l2 spectators in e3,e4,e5 and 32 D5-style points with spectators (s; t1, t2) in e3; e3,e4, so the
O(8)-invariance assumption is tested as well); on failure a third CRT prime is added and the result verified mod a fourth prime.
Before generation each graph is cross-checked against the numpy evaluator d5_core.fast_p1p2 (validated against the 352-dim brute
force in D5) at 4 Gram points.  Per-graph checkpoint *.partial.json (resumable).  Same stored format as d5_gen.py.
Run: python3 -B d6_gen.py PIECE CASE [PART]      PIECE in p1p2, p1p1;  CASE in gauge1, mutation, control, gauge2"""
import sys, os, time, json, hashlib, numpy as np
import d6_fast as F
from d6_gram import gram_set, realize, interpolate_gram
NS = F.__dict__
piece, name = sys.argv[1], sys.argv[2]
PART = sys.argv[3] if len(sys.argv) > 3 else None
EVAL = {'p1p1': F.fast_p1p1_tau, 'p1p2': F.fast_p1p2_tau}[piece]
REF = {'p1p1': NS['fast_p1p1'], 'p1p2': NS['fast_p1p2']}[piece]
PRIMES = [1048573, 1048549]; P3 = 1048517; PX = [1048433, 1048361]
H, msign = NS['case_H2'](name); only_vertex = (name == 'mutation')
Gs = {}
def getG(p):
    if p not in Gs: Gs[p] = NS['Grav'](p, H, msign)
    return Gs[p]
ckpt = f'd6_numer_{piece}_{name}' + (f'_{PART}' if PART else '') + '.partial.json'
results = json.load(open(ckpt)) if os.path.exists(ckpt) else {}
rngc = np.random.default_rng(99); BATCH = 128; t0 = time.time()
def gram_of_rows(rows, P, style):
    out = []
    for r in rows:
        r = [int(x) for x in r]
        if style == 'gram': c11, c12, c22 = (r[6] + 1)**2, r[7], r[8]
        else: c11, c12, c22 = r[6]**2, r[6]*r[7], r[7]**2 + r[8]**2
        out.append(r[:6] + [c11 % P, c12 % P, c22 % P])
    return out
def peval(poly, x, P):
    v = 0
    for m, c in poly.items():
        t = c
        for xi, ei in zip(x, m):
            if ei: t = t*pow(xi, ei, P) % P
        v += t
    return v % P
def verify(poly, g, P):
    rows = rngc.integers(0, P - 2, (32, 9)); ptsG = realize(rows, P)
    rows9 = rngc.integers(0, P, (32, 9)); rows9[:, 6] = np.maximum(rows9[:, 6], 1)
    direct = np.concatenate([EVAL(getG(P), g, ptsG), EVAL(getG(P), g, rows9)])
    xs = gram_of_rows(rows, P, 'gram') + gram_of_rows(rows9, P, 'd5')
    return all((peval(poly, x, P) - int(dv)) % P == 0 for x, dv in zip(xs, direct))
log = open(ckpt.replace('.partial.json', '.log'), 'a')
def say(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); log.write(s + '\n'); log.flush()
say('start', piece, name, PART, time.strftime('%H:%M:%S'))
for g in NS['graphs']():
    ins, segA, segB, segC = NS['build'](g)
    if only_vertex and not (ins['x'] or ins['y']): continue
    key = '%s|%s|%s' % g
    if PART is not None and key not in open(f'part_{PART}.txt').read().splitlines(): continue
    if key in results: say(key, 'from checkpoint'); continue
    MAP = NS['family_map'](segA + segB + segC); d = NS['degree'](ins); idx = gram_set(d)
    # cross-check against the numpy evaluator (validated against brute force in D5)
    chk = realize(idx[len(idx)//3:len(idx)//3 + 4], PRIMES[0])
    assert np.array_equal(EVAL(getG(PRIMES[0]), g, chk) % PRIMES[0], REF(getG(PRIMES[0]), g, chk) % PRIMES[0]), key + ': tau kernel != numpy evaluator'
    def modpoly(p):
        P = realize(idx, p)
        vals = np.concatenate([EVAL(getG(p), g, P[i0:i0 + BATCH]) for i0 in range(0, len(P), BATCH)])
        return interpolate_gram({m: int(v) for m, v in zip(idx, vals)}, d, p)
    primes = list(PRIMES); per = [modpoly(p) for p in primes]
    while True:
        keys = set().union(*[set(x) for x in per])
        poly = {m: NS['crt_sym']([x.get(m, 0) for x in per], primes) for m in keys}; poly = {m: c for m, c in poly.items() if c}
        if verify(poly, g, P3 if len(primes) == 2 else PX[1]): break
        assert len(primes) == 2, 'CRT with three primes failed verification'
        say(key, 'two-prime CRT failed verification: adding a third prime')
        primes.append(PX[0]); per.append(modpoly(PX[0]))
    results[key] = dict(index=MAP[2], sign=(-1)**(len(ins['A']) + len(ins['B']) + len(ins['C'])), scale=NS['scale_of_grav'](ins),
                        map=[MAP[0].tolist(), MAP[1].tolist()], degree=d, nterms=len(poly), primes=primes,
                        poly=[[list(m), str(c)] for m, c in sorted(poly.items())])
    json.dump(results, open(ckpt, 'w'))
    say(key, 'deg', d, 'points', len(idx), 'index', MAP[2], 'terms', len(poly), 'maxbits', max((abs(int(c)).bit_length() for c in poly.values()), default=0),
        'primes', len(primes), f'{time.time()-t0:.0f}s', time.strftime('%H:%M:%S'))
canon = json.dumps(dict(piece=piece, case=name, H={str(a): H[a].tolist() for a in H}, msign=msign, graphs=results), sort_keys=True)
out = f'd6_numer_{piece}_{name}' + (f'_{PART}' if PART else '') + '.json'
open(out, 'w').write(canon)
say('wrote', out, 'sha256:', hashlib.sha256(canon.encode()).hexdigest())
