"""Exact post-processing of grav_rs_loop.out: rewrite Gamma(m/2 - eps) = (11/2-eps)_{(m-11)/2} Gamma(11/2-eps), cancel, factor.
Run: python3 grav_rs_post.py [file]   (default grav_rs_loop.out; also reads grav_rs_plane2.out)"""
import sympy as sp, json, sys, hashlib
eps = sp.Symbol('epsilon')
G0 = sp.Symbol('G0')
def rat(expr_str):
    ex = sp.sympify(expr_str, locals={'epsilon': eps})
    reps = {}
    for g in ex.atoms(sp.gamma):
        a = g.args[0]
        m = sp.nsimplify(2*(a + eps))          # a = m/2 - eps
        assert m.is_integer and m >= 11, a
        reps[g] = sp.rf(sp.Rational(11, 2) - eps, int((m - 11)/2))*G0
    ex = ex.xreplace(reps)
    return sp.factor(sp.cancel(sp.together(ex)))
if __name__ == '__main__':
    fn = sys.argv[1] if len(sys.argv) > 1 else 'grav_rs_loop.out'
    data = json.loads(open(fn).read())
    res = []
    for row in data:
        name, pl, am = row[0], row[-2], row[-1]
        P, A = rat(pl), rat(am)
        assert G0 not in P.free_symbols and G0 not in A.free_symbols
        print(name, '| plane =', P, '| ambient =', A, '| ambient/eps at 0 =', sp.limit(A/eps, eps, 0) if A != 0 else 0)
        res.append((name, str(P), str(A)))
    print('post sha256:', hashlib.sha256(json.dumps(res).encode()).hexdigest())
