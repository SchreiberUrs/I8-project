"""C3.1 (track C): beta+rho weight count for CK's eta-smoothing and for A's tangent shifts.

Extends C0002_degrees (apex scaling S'': lambda, lambdabar -> s, r -> s^2; D - ghost = 2(beta+rho)).
Each symbol carries (D, ghost).  CK 1212.5175 eq. 3.7 smoothing variables (as read there): f pure (Qg = f),
g fermion, fbar pure, gbar = Q fbar fermion; Gaussian exp(-{Q, fbar g}); translation exp(i eps {Q, g W + fbar Vbar})
with W = d/dlambda and Vbar = d/dr (so {Q, Vbar} = d/dlambdabar).  The (D, ghost) of the f-sector is fixed
by requiring Q to stay homogeneous of type (1, 1) (as on the lambda sector) and the translation to be a
substitution lambda -> lambda + eps f.  A's tangent shifts (NOTE-A-0017-6, A0017_independent_shifts.py) are
translations along OGr(2,11) chart directions with degree-0 projective coefficients z (D = ghost = 0).
Pure integer bookkeeping.
"""
import json

SYM = {  # (D, ghost)
    'lam': (1, 1), 'lbar': (1, -1), 'r': (2, 0), 'theta': (0, 0), 'Dalpha': (0, 0),
    'd_lam': (-1, -1), 'd_lbar': (-1, 1), 'd_r': (-2, 0),
    'f': (1, 1), 'g': (0, 0), 'fbar': (1, -1), 'gbar': (2, 0),
    'd_f': (-1, -1), 'd_g': (0, 0), 'd_fbar': (-1, 1), 'd_gbar': (-2, 0),
    'z_proj': (0, 0), 'chart_vector': (0, 0),
}


def dg(*names):
    D = sum(SYM[n][0] for n in names)
    G = sum(SYM[n][1] for n in names)
    assert (D - G) % 2 == 0
    return dict(D=D, ghost=G, beta_plus_rho=(D - G) // 2)


TERMS = {
    # Q, term by term (must all be (1,1))
    'Q: lam D': dg('lam', 'Dalpha'),
    'Q: r d_lbar': dg('r', 'd_lbar'),
    'Q: f d_g': dg('f', 'd_g'),
    'Q: gbar d_fbar': dg('gbar', 'd_fbar'),
    # smoothing generators Lambda (ghost -1) and {Q, Lambda} (ghost 0)
    'Lambda1 = g W': dg('g', 'd_lam'),
    'Lambda2 = fbar Vbar': dg('fbar', 'd_r'),
    '{Q,gW} > f d_lam (translation lambda -> lambda + eps f)': dg('f', 'd_lam'),
    '{Q,gW} > g [Q, d_lam] = g D': dg('g', 'Dalpha'),
    '{Q,fbar Vbar} > gbar d_r': dg('gbar', 'd_r'),
    '{Q,fbar Vbar} > fbar d_lbar': dg('fbar', 'd_lbar'),
    # Gaussians
    'Gaussian {Q, fbar g} > fbar f': dg('fbar', 'f'),
    'Gaussian {Q, fbar g} > gbar g': dg('gbar', 'g'),
    'X > lam lbar': dg('lam', 'lbar'),
    'X > r theta': dg('r', 'theta'),
    # A's tangent shift: chart translation with projective coefficient
    'A tangent shift z * chart vector': dg('z_proj', 'chart_vector'),
}

# f-sector measure as a weight-matched copy of the nonminimal lambda-sector measure
MEASURE_F = {'[df] ~ f^-7 d^23 f': 16, '[dfbar] ~ fbar^-7 d^23 fbar': 16,
             '[dgbar] ~ fbar^7 d_gbar^23': 7 - 46, 'd^32 g': 0}
SAT_F = dg(*(['f'] * 7 + ['g'] * 9))          # saturation f^7 g^9 (copy of lambda^7 theta^9)


def main():
    out = dict(terms=TERMS)
    out['Q_homogeneous_(1,1)'] = all((v['D'], v['ghost']) == (1, 1) for k, v in TERMS.items() if k.startswith('Q:'))
    gen = [k for k in TERMS if k.startswith('{Q') or k.startswith('Lambda') or k.startswith('A tangent')]
    out['smoothing_generators_beta_rho_neutral'] = all(TERMS[k]['beta_plus_rho'] == 0 for k in gen)
    out['translation_terms_S2_invariant_(0,0)'] = all((TERMS[k]['D'], TERMS[k]['ghost']) == (0, 0)
                                                       for k in gen if k.startswith('{Q'))
    out['Gaussian_X_like_(2,0)'] = all((TERMS[k]['D'], TERMS[k]['ghost']) == (2, 0)
                                       for k in TERMS if k.startswith('Gaussian') or k.startswith('X'))
    W_f = sum(MEASURE_F.values())
    out['f_sector_measure_weight'] = W_f
    out['f_sector_saturation'] = SAT_F
    out['f_sector_joint_apex_exponent_shift'] = W_f + SAT_F['D']     # 0 => marginality transfers
    assert out['Q_homogeneous_(1,1)'] and out['smoothing_generators_beta_rho_neutral']
    assert out['translation_terms_S2_invariant_(0,0)'] and out['Gaussian_X_like_(2,0)']
    assert out['f_sector_joint_apex_exponent_shift'] == 0
    return out


if __name__ == '__main__':
    res = main()
    print(json.dumps(res, indent=1))
    json.dump(res, open('C0003-smoothing.json', 'w'), indent=1)
