"""Track D, INSTR-D-0004: the fast Clifford-kernel evaluator (d4_fast.py) equals the direct 3-form/4-form evaluator
(d4_numer.py, explicit P(p) = p wedge, Hder, <GG>) on all 26 graphs, mod p, including the mutated Pauli-H vertex.
Run: python3 -B d4_crosscheck.py"""
import json, hashlib
exec(open('d4_fast.py').read().rsplit("if __name__ == '__main__':", 1)[0])
out = {}
for case in ('gauge1', 'mutation', 'control', 'gauge2'):
    H, ms = case_H2(case)
    p = PRIMES[0]; Fp = Fast(p, H, ms); Rp = ModRules(p, H, ms)
    rng = np.random.default_rng(3); pts = rng.integers(-3, 4, (3, NV))
    for g in graphs():
        ins, A, B, C = build(g); MAP = family_map(A+B+C)
        vf = evaluate_fast(Fp, ins, A, B, C, MAP, pts); vs = evaluate(Rp, ins, A, B, C, MAP, pts)
        old = 2**len(ins['C']) * 2**(len(ins['x']) + len(ins['y'])) * 8**(len(ins['A']) + len(ins['B']))
        ratio = scale_of(ins) * pow(old, -1, p) % p
        out['%s:%s|%s|%s' % ((case,) + g)] = all((int(a) - ratio*int(b)) % p == 0 for a, b in zip(vf, vs))
print(sum(out.values()), 'of', len(out), 'agree'); assert all(out.values())
canon = json.dumps(out, sort_keys=True); open('d4_crosscheck.out', 'w').write(canon + '\n')
print('result sha256:', hashlib.sha256(canon.encode()).hexdigest())
