"""Track D, D8.1 control: the delta_1 machinery of d8_bdagger.py applied to the three separate cyclic pieces of c_ij
(c^(1)_ij = -K_ijk k^k, c^(2)_ij = -K_kij k^k, c^(3)_ij = -K_jki k^k; their sum/3 is CK's c_ij).  The method must report a
nonzero divergence for at least one piece, otherwise delta_1 = 0 for CK's b would carry no information.
python3 -B d8_bdagger_ctrl.py [seed]"""
import os, sys, json, time
sys.path.insert(0, os.getcwd())
import numpy as np
import d8_bdagger as DB
from d8_bdagger import *

def make_cmat(which):
    def cm(pt, slot=0):
        K = c_term(pt, CK.b1_piece, 1, [slot]); kup = pt.kup
        pieces = [np.tensordot(K, kup, axes=([2], [0])) % P, np.tensordot(K, kup, axes=([0], [0])) % P,
                  np.tensordot(K, kup, axes=([1], [0])).T % P]
        return (-pieces[which]) % P
    return cm

if __name__ == '__main__':
    s = int(sys.argv[1]) if len(sys.argv) > 1 else 1
    pt = Point(s); out = {'prime': P, 'seed': s}
    for which in range(3):
        DB.cmat = make_cmat(which)
        t0 = time.time()
        d = DB.delta1(pt.lam, pt.lb, pt.sl, pt.k)
        out['piece%d' % (which + 1)] = dict(delta=int(d), nonzero=bool(d), seconds=round(time.time() - t0, 1))
        print(which + 1, out['piece%d' % (which + 1)], flush=True)
    json.dump(out, open(os.environ.get('OUT', 'd8_bdagger_ctrl.json'), 'w'), indent=1)
