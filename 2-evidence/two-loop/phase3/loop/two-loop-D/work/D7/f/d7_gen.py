"""Track D, INSTR-D-0007 (D7.1): exact numerator generator for [P2P2] with the fused evaluator (d7_p2p2.fast_p2p2_fused),
interpolated in the Gram variables (d6_gram, 7330 / 1732 / 300 points at d = 8 / 6 / 4).  Same pipeline as d6_gen.py:
two primes -> symmetric CRT -> verification against direct evaluations mod a fresh prime at 64 points (32 Gram-realised, 32
D5-style, so O(8) invariance is tested); on failure a third CRT prime is added and the result verified mod a fourth prime.
Resumable at point-batch granularity: the values of each (graph, prime) are saved to d7_vals/<case>/<graph>_<p>.npy together with
the number of points done (every ~60 s), so a killed run loses at most a minute.  Before a graph is generated, the fused evaluator
is cross-checked against the reference evaluator d6_p2p2.fast_p2p2_tau (validated against brute force) at one Gram point.
Stored numerator = 2^(1+nC) x brute(a = 0, b = 1) numerator (the D5/D6 scale: S9 x9, RS x32, Pi x2, C x2, Pauli-H x4).
Run: python3 -B d7_gen.py CASE PART      (graphs of part_<PART>.txt; result d7_numer_p2p2_<CASE>_<PART>.json)"""
import sys, os, time, json, hashlib, numpy as np
import d7_p2p2 as D, d6_p2p2 as Q
from d6_gram import gram_set, realize, interpolate_gram
NS = D.NS
name, PART = sys.argv[1], sys.argv[2]
PRIMES = [1048573, 1048549]; P3 = 1048517; PX = [1048433, 1048361]; NPT = 4
# graphs with many C-kernel term pairs use 2-point batches (memory ~1.5 GB instead of ~3 GB per process)
HEAVY = {'x|C|None', 'y|C|None', 'C|x|None', 'C|y|None', 'C|C|(1, 2)', 'C|C|(2, 1)', 'A|C|None', 'B|C|None', 'C|A|None', 'C|B|None'}
H, msign = NS['case_H2'](name)
Gs = {}
def getG(p):
    if p not in Gs: Gs[p] = NS['Grav'](p, H, msign)
    return Gs[p]
EVAL = lambda G, g, pts: np.concatenate([D.fast_p2p2_fused(G, g, pts[i:i + NPT]) for i in range(0, len(pts), NPT)])
ckpt = f'd7_numer_p2p2_{name}_{PART}.partial.json'
results = json.load(open(ckpt)) if os.path.exists(ckpt) else {}
vdir = f'd7_vals/{name}'; os.makedirs(vdir, exist_ok=True)
log = open(f'd7_numer_p2p2_{name}_{PART}.log', 'a')
def say(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); log.write(s + '\n'); log.flush()
rngc = np.random.default_rng(99)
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
def values(g, key, d, idx, p):
    """resumable evaluation of all Gram points of a graph mod p"""
    fn = f'{vdir}/{key.replace("|", "_").replace(" ", "")}_{p}.npz'
    if os.path.exists(fn):
        z = np.load(fn); vals, done = z['vals'], int(z['done'])
    else: vals, done = np.zeros(len(idx), dtype=np.int64), 0
    if done < len(idx):
        P = realize(idx, p); G = getG(p); t0 = time.time(); tl = t0
        for i0 in range(done, len(idx), NPT):
            vals[i0:i0 + NPT] = D.fast_p2p2_fused(G, g, P[i0:i0 + NPT]); done = min(i0 + NPT, len(idx))
            if time.time() - tl > 60 or done == len(idx):
                np.savez(fn + '.tmp.npz', vals=vals, done=done); os.replace(fn + '.tmp.npz', fn); tl = time.time()
        say(key, 'prime', p, 'evaluated', len(idx), 'points', time.strftime('%H:%M:%S'))
    return vals
say('start p2p2', name, PART, time.strftime('%H:%M:%S'))
MAXG = int(os.environ.get('MAXG', '0')); newg = 0     # MAXG > 0: exit (code 3) after MAXG new graphs, so a fresh process frees memory
for g in NS['graphs']():
    key = '%s|%s|%s' % g
    if key not in open(f'part_{PART}.txt').read().splitlines(): continue
    if key in results: say(key, 'from checkpoint'); continue
    NPT = 1 if key.startswith('C|C') else (2 if key in HEAVY else 4)     # C|C: ~3 GB per process at 2-point batches
    ins, segA, segB, segC = NS['build'](g); MAP = NS['family_map'](segA + segB + segC); d = NS['degree'](ins); idx = gram_set(d)
    chk = realize(idx[len(idx)//3:len(idx)//3 + 1], PRIMES[0])
    a = int(D.fast_p2p2_fused(getG(PRIMES[0]), g, chk)[0]); b = int(Q.fast_p2p2_tau(getG(PRIMES[0]), g, chk)[0])
    assert (a - b) % PRIMES[0] == 0, key + ': fused != reference'
    say(key, 'fused == reference (d6_p2p2) at one Gram point: True')
    primes = list(PRIMES); per = [interpolate_gram({m: int(v) for m, v in zip(idx, values(g, key, d, idx, p))}, d, p) for p in primes]
    while True:
        keys = set().union(*[set(x) for x in per])
        poly = {m: NS['crt_sym']([x.get(m, 0) for x in per], primes) for m in keys}; poly = {m: c for m, c in poly.items() if c}
        if verify(poly, g, P3 if len(primes) == 2 else PX[1]): break
        assert len(primes) == 2, 'CRT with three primes failed verification'
        say(key, 'two-prime CRT failed verification: adding a third prime')
        primes.append(PX[0]); per.append(interpolate_gram({m: int(v) for m, v in zip(idx, values(g, key, d, idx, PX[0]))}, d, PX[0]))
    results[key] = dict(index=MAP[2], sign=(-1)**(len(ins['A']) + len(ins['B']) + len(ins['C'])), scale=NS['scale_of_grav'](ins),
                        map=[MAP[0].tolist(), MAP[1].tolist()], degree=d, nterms=len(poly), primes=primes,
                        poly=[[list(m), str(c)] for m, c in sorted(poly.items())])
    json.dump(results, open(ckpt + '.tmp', 'w')); os.replace(ckpt + '.tmp', ckpt)
    say(key, 'deg', d, 'points', len(idx), 'index', MAP[2], 'terms', len(poly), 'maxbits', max((abs(int(c)).bit_length() for c in poly.values()), default=0),
        'primes', len(primes), time.strftime('%H:%M:%S'))
    newg += 1
    if MAXG and newg >= MAXG: say('exit after', newg, 'new graph(s) (MAXG)'); sys.exit(3)
canon = json.dumps(dict(piece='p2p2', case=name, H={str(a): H[a].tolist() for a in H}, msign=msign, graphs=results), sort_keys=True)
out = f'd7_numer_p2p2_{name}_{PART}.json'
open(out, 'w').write(canon)
say('wrote', out, 'sha256:', hashlib.sha256(canon.encode()).hexdigest())
