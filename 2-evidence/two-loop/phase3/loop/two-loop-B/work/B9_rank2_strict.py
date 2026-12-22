"""Strict four-dimensional nonsoft rank-two chart and longitudinal flag test."""
from itertools import combinations, product
from pathlib import Path
from math import comb

from B9_rank3_strict import Mat, E, gamma, axis, join, stack, ker, W, sha256, json


def frame(n):
    h = [(1,0),(0,1)]
    h += [(i+1,(-1)**i*(i+2)) for i in range(n-3)]
    h += [tuple(-sum(v[a] for v in h) for a in range(2))]
    hs = [a*E[0]+b*E[1] for a,b in h]
    hard = stack([gamma(v) for v in hs])
    vac = join([axis(32,4*i) for i in range(8)])
    assert hard.rank() == 24 and not any((hard*vac).entries())
    # c-labels are conserved modulo the two longitudinal tilts. The dual normal
    # momenta t have sum t_i h_i=0 modulo common translation of all t_i.
    ang = Mat([list(r) for r in zip(*h)])
    t = ker(ang)
    c = ker(Mat([[1]*n]))
    pair = t.transpose()*c
    assert pair.rank() == n-3
    assert ang*Mat([[1]]*n) == Mat(2,1)
    return dict(waves=n,hard=hard.rank(),residual_label_pairing=pair.rank())


def test(n,D):
    M = n-3
    e = 3*n-48+3*D
    if e < 0 or D > 7:
        return None
    twist_g = 1-D-M
    # At strict v-normal order D, H^D is taken on the ghost P^7.
    # D=6,e=0 is an intermediate cohomology of an ordinary line.
    vanish_g = e == 0 and 0 < D < 7
    if D == 7 and e == 0:
        fibre = comb(-twist_g-1,7)
        assert fibre == 330
    else:
        fibre = None
    # On the longitudinal sigma-line projective space P^M the raw
    # sigma degree D-1 meets (det T)^7, leaving O(D-8).
    twist_sigma = D-8
    # Q_sigma is the tautological quotient. Tensor its two-term resolution e times.
    # Schur summands in Q_sigma^tensor e are direct summands in characteristic zero.
    line_degrees = [twist_sigma-j for j in range(e+1)]
    flag_acyclic = all(-M <= degree < 0 for degree in line_degrees)
    return dict(waves=n,D=D,M=M,extra_holes=e,ghost_twist=twist_g,
                local_fibre_dimension_before_flavours=fibre,line_ghost_zero=vanish_g,
                longitudinal_twists=line_degrees,all_longitudinal_line_terms_acyclic=flag_acyclic)


def run():
    data = [x for n in range(4,11) for D in range(8) if (x:=test(n,D))]
    assert [(x["waves"],x["D"],x["extra_holes"]) for x in data] == [(9,7,0),(10,6,0),(10,7,3)]
    assert all(r["all_longitudinal_line_terms_acyclic"] for r in data)
    # The local n=9 Spin(7) invariant quartic is the square of the metric.
    # The Spin(5) x Spin(2) split spinor has the same one invariant, (u.J.v)^2.
    overall = dict(normal=data,hard_frame=[frame(n) for n in (7,8,9,10)],
                   inputs={p.name:sha256(p.read_bytes()).hexdigest()
                           for p in (Path(__file__),W/"B9_rank3_strict.py",W/"B8_plane_reconstruct.py")})
    f=W/"B9-rank2-strict.json"
    f.write_text(json.dumps(overall,separators=(",",":"))+"\n",encoding="utf-8")
    print(data,sha256(f.read_bytes()).hexdigest(),flush=True)


if __name__ == "__main__":
    run()
