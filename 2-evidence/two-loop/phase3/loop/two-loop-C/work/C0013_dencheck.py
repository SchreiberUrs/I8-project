"""C13.2 check of the denominator method on a known case: the physical E1Theta (vertex 1, t0 = 5, 6 slots) restricted to
one skeleton pattern (PATSUB=0) gives an s-denominator D1; it must coincide with the reduced denominator of the full
E1Theta (C0012-e1theta-sorders-jx1.json), and G*D1 on 13 of the 22 full values must be a verified polynomial with the
known order (flat -4)."""
import os as _os, sys, json
sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
_os.environ['PATSUB'] = '0'
_os.environ.setdefault('PIN', '1')
_os.environ['A6'] = '0,1,2,3,4,5'
from C0004_bghost import P, inv
from C0010_surplus import Surplus
from C0012_sorders import contourize, detB
from C0012_denoms import ratfit_full
from C0013_e3theta import theta_sum
from C0013_e3theta_fit import polyfit_order, ev
vals = []
for s in range(1, 23):
    st = Surplus(Aprime=(0, 1, 2, 3, 4))
    F = contourize(st, s, 6)
    v = theta_sum(st, 5, (1,), list(range(6)), iv_of_c=lambda c: {1: st.ivec_fast(5, 1, [st.theta_row(c)], mode='Lambda')})
    vals.append(int(v * F % P * inv(detB(st, 5)) % P))
r1 = ratfit_full(list(range(1, 23)), vals)
full = json.load(open('C0012-e1theta-sorders-jx1.json'))['fits']['jx1_t5']
same = r1.get('D') == full['D']
Ns = [g * ev(r1['D'], s) % P for s, g in zip(range(1, 14), full['values'][:13])]
pf = polyfit_order(list(range(1, 14)), Ns)
oD = next(k for k, c in enumerate(r1['D']) if c)
out = dict(single_pattern={k: r1.get(k) for k in ('degN', 'degD', 'order_at_0')}, D_single=r1.get('D'), D_full=full['D'],
           denominators_equal=same, full_on_13_points=pf, flat_order_from_13=(pf.get('order_at_0') - oD if pf.get('order_at_0') is not None else None),
           flat_order_known=full['order_at_0'])
print(out)
json.dump(out, open('C0013-dencheck.json', 'w'), indent=1)
