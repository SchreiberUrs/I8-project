"""Free RR and mixed Ramond identities for the proposed local source transfer.

All entries are exact. Clifford multiplication uses the regular representation
of Cl(10) in the ordered monomial basis. No loop amplitudes are evaluated.
"""
from collections import defaultdict
from fractions import Fraction as F

D = 10


def plus(*terms):
    out = defaultdict(F)
    for scale, vector in terms:
        for slot, value in vector.items():
            out[slot] += scale * value
    return {k:v for k,v in out.items() if v}


def left_gamma(i, v):
    bit = 1 << i
    return {slot ^ bit: (-1)**((slot & (bit-1)).bit_count())*c for slot,c in v.items()}


def right_gamma(i, v):
    return {slot ^ (1 << i): (-1)**((slot >> (i+1)).bit_count())*c for slot,c in v.items()}


def slash(p, v, right=False):
    op = right_gamma if right else left_gamma
    return plus(*[(c, op(i,v)) for i,c in enumerate(p) if c])


def exterior(p, v, create):
    # Wedge by p or contract by p, on exterior forms, in Euclidean conventions.
    return plus(*[(c, left_gamma(i, {s:a for s,a in v.items() if bool(s & (1<<i)) != create}))
                  for i,c in enumerate(p) if c])


def rr_check():
    count = 0
    for p in [(1,2,0,0,0,0,0,0,0,-1), (0,0,1,0,0,1,0,-1,0,0)]:
        p2 = sum(c*c for c in p)
        for s in range(1<<D):
            k = s.bit_count()
            if k not in (0,2,4):
                continue
            v = {s:1}
            ordinary = exterior(p, exterior(p,v,False), True)
            doubled = slash(p, slash(p, v), right=True)
            assert doubled == plus((p2,v),(-2,ordinary))
            count += 1
    return count


def trace(psi):
    return plus(*[(1,left_gamma(i,v)) for i,v in enumerate(psi)])


def dot(p, psi):
    return plus(*list(zip(p,psi)))


def rarita(p, psi):
    gp = trace(psi)
    combo = plus((1,slash(p,gp)),(-1,dot(p,psi)))
    return [plus((1,slash(p,v)),(-c,gp),(1,left_gamma(i,combo)))
            for i,(c,v) in enumerate(zip(p,psi))]


def mixed_check():
    p = (1,-2,0,3,1,0,0,-1,2,0)
    psi = [{(3*i+1) % (1<<D): i+1, 11 << (i%5): -2} for i in range(D)]
    chi = {2:3, 27:2}
    gauge = {13:2, 31:-1}
    dg = [plus((c,gauge)) for c in p]
    assert trace(dg) == slash(p,gauge) and not any(rarita(p,dg))
    lam = plus((1,trace(psi)),(-1,chi))
    gp = [left_gamma(i,lam) for i in range(D)]
    prim = [plus((1,v),(-F(1,D-2),g)) for v,g in zip(psi,gp)]
    rawpsi = [plus((1,slash(p,v)),(-c,chi)) for v,c in zip(psi,p)]
    rawchi = plus((1,slash(p,chi)),(-1,dot(p,psi)))
    transformed = [plus((1,v),(1,left_gamma(i,rawchi))) for i,v in enumerate(rawpsi)]
    assert transformed == rarita(p,prim)
    dilatino = plus((-1,rawchi),(F(1,D-2),trace(transformed)))
    assert dilatino == plus((-F(1,D-2),slash(p,lam)))
    assert not plus((1,dot(p,rawpsi)),(1,slash(p,rawchi)))
    return D-2


if __name__ == "__main__":
    print("RR Clifford and exterior identities:", rr_check())
    print("Rarita gauge, Noether and diagonalization checks; D-2 =", mixed_check())
