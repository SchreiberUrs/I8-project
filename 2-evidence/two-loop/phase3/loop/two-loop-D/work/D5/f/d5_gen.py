"""Track D, INSTR-D-0005 (D5.1). Exact numerator generator for one piece of the gravitino-Pauli sector (d5_core.py).
Same interpolation/CRT/verification as d4_fast.py: Newton interpolation on the simplex lattice mod two primes, CRT, then the
integer polynomial is verified against fresh evaluations mod a third prime at 64 random points per graph; if that fails
(coefficients beyond the two-prime range), a third CRT prime is added and the result verified mod a fourth prime.
Per-graph checkpoint file *.partial.json (resumable).
Stored numerator = scale x true (i-stripped) numerator, scale = 9^(#gravitino propagators) 32^(#RS insertions) 2^(1+nC) 2^nC 4^(#Pauli-H).
Run: python3 -B d5_gen.py PIECE CASE      PIECE in p1p1 (p1p2, p2p2 when available); CASE in gauge1, mutation, control"""
import sys, time, json, hashlib, numpy as np
exec(open('d5_core.py').read())
piece, name = sys.argv[1], sys.argv[2]
import os
if os.path.exists(f'skip_{piece}_{name}'): print('skipped by flag'); sys.exit(0)
EVAL = {'p1p1': fast_p1p1, 'p1p2': fast_p1p2}[piece]
PART = sys.argv[3] if len(sys.argv) > 3 else None          # optional: comma-free part name; graph list read from part_<PART>.txt
PRIMES[:] = [1048573, 1048549]; P3 = 1048517; PX = [1048433, 1048361]   # PX: extra CRT prime + new verification prime, used adaptively
H, msign = case_H2(name); only_vertex = (name == 'mutation')
t0 = time.time(); Gs = {p: Grav(p, H, msign) for p in PRIMES + [P3]}; print('setup %.0fs' % (time.time() - t0), flush=True)
def getG(p):
    if p not in Gs: Gs[p] = Grav(p, H, msign)
    return Gs[p]
ckpt = f'd5_numer_{piece}_{name}' + (f'_{PART}' if PART else '') + '.partial.json'
results = json.load(open(ckpt)) if os.path.exists(ckpt) else {}
rngc = np.random.default_rng(99); BATCH = 256
def verify(poly, g, P):
    test = rngc.integers(-4, 5, (64, NV)); direct = EVAL(getG(P), g, test)
    for row, dv in zip(test, direct):
        v = 0
        for m, c in poly.items():
            t = c
            for xi, ei in zip(row, m):
                if ei: t *= int(xi)**ei
            v += t
        if (v - int(dv)) % P: return False
    return True
for g in graphs():
    ins, segA, segB, segC = build(g)
    if only_vertex and not (ins['x'] or ins['y']): continue
    if PART is not None and ('%s|%s|%s' % g) not in open(f'part_{PART}.txt').read().splitlines(): continue
    key = '%s|%s|%s' % g
    if key in results: print(key, 'from checkpoint', flush=True); continue
    MAP = family_map(segA + segB + segC); d = degree(ins); pts = simplex(d); P = np.array(pts, dtype=np.int64)
    def modpoly(p): 
        vals = np.concatenate([EVAL(getG(p), g, P[i0:i0+BATCH]) for i0 in range(0, len(P), BATCH)])
        return interpolate({pt: int(v) for pt, v in zip(pts, vals)}, d, p)
    primes = list(PRIMES); per = [modpoly(p) for p in primes]
    while True:
        keys = set().union(*[set(x) for x in per])
        poly = {m: crt_sym([x.get(m, 0) for x in per], primes) for m in keys}; poly = {m: c for m, c in poly.items() if c}
        if verify(poly, g, P3 if len(primes) == 2 else PX[1]): break
        assert len(primes) == 2, 'CRT with three primes failed verification'
        print(key, 'two-prime CRT failed verification: adding a third prime', flush=True)
        primes.append(PX[0]); per.append(modpoly(PX[0]))
    gram = spectator_to_gram(poly)
    results[key] = dict(index=MAP[2], sign=(-1)**(len(ins['A']) + len(ins['B']) + len(ins['C'])), scale=scale_of_grav(ins),
                        map=[MAP[0].tolist(), MAP[1].tolist()], degree=d, nterms=len(gram), primes=primes, poly=[[list(m), str(c)] for m, c in sorted(gram.items())])
    json.dump(results, open(ckpt, 'w'))
    print(key, 'deg', d, 'index', MAP[2], 'terms', len(gram), 'maxbits', max((abs(int(c)).bit_length() for c in gram.values()), default=0), 'primes', len(primes), f'{time.time()-t0:.0f}s', flush=True)
canon = json.dumps(dict(piece=piece, case=name, H={str(a): H[a].tolist() for a in H}, msign=msign, graphs=results), sort_keys=True)
open(f'd5_numer_{piece}_{name}' + (f'_{PART}' if PART else '') + '.json', 'w').write(canon)
print('result sha256:', hashlib.sha256(canon.encode()).hexdigest())
