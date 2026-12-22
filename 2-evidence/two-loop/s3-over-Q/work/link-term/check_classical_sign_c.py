"""Independent exact checks for the classical sign, using only the standard library.

Run from link-term with: nice -n 19 python3 -B check_classical_sign_c.py
"""
from fractions import Fraction as F
from itertools import combinations, permutations
from math import factorial, prod
import os

os.sched_setaffinity(0, {min(os.sched_getaffinity(0))})
if os.getpriority(os.PRIO_PROCESS, 0) < 19:
    os.nice(19 - os.getpriority(os.PRIO_PROCESS, 0))
assert os.getpriority(os.PRIO_PROCESS, 0) == 19
assert len(os.sched_getaffinity(0)) == 1

def basis(n, i):
    return tuple(int(i == j) for j in range(n))

def add(*vectors):
    return tuple(map(sum, zip(*vectors)))

def scale(c, v):
    return tuple(c * x for x in v)

def dot(a, b):
    return sum(x * y for x, y in zip(a, b))

def lower(v):
    return v[3:] + v[:3]

def metric(a, b):
    return dot(a, lower(b))

def bivector(p, v):
    pl, vl = lower(p), lower(v)
    return [[px * vy - vx * py for py, vy in zip(pl, vl)] for px, vx in zip(p, v)]

def multiply(a, b):
    cols = list(zip(*b))
    return [[dot(row, col) for col in cols] for row in a]

def trace(*matrices):
    value = matrices[0]
    for mat in matrices[1:]:
        value = multiply(value, mat)
    return sum(row[i] for i, row in enumerate(value))

def t8(a, b, c, d):
    connected = trace(a,b,c,d) + trace(a,c,b,d) + trace(a,c,d,b)
    pairs = trace(a,b)*trace(c,d) + trace(a,c)*trace(b,d) + trace(a,d)*trace(b,c)
    return 8 * connected - 2 * pairs

def sign(order):
    inversions = sum(x > y for i, x in enumerate(order) for y in order[i+1:])
    return (-1)**inversions

def determinant(cols):
    return sum(sign(p) * prod(col[i] for col, i in zip(cols, p))
               for p in permutations(range(len(cols))))

def einstein_check(strength, shear):
    e1,e2,e3,f1,f2,f3 = (basis(6,i) for i in range(6))
    p1,p3 = e1,e2
    p2 = add(scale(strength, add(f1, scale(-1,f2))), scale(shear, add(e1,e2)))
    p4 = scale(-1,add(p1,p2,p3))
    momenta = (p1,p2,p3,p4)
    polarizations = (e3,e3,f3,f3)
    assert all(metric(p,p) == metric(p,v) == metric(v,v) == 0
               for p,v in zip(momenta, polarizations))
    s,t,u = (metric(add(p1,p),add(p1,p)) for p in (p2,p3,p4))
    assert t == 0 and u == -s and s != 0
    single_trace_tensor = t8(*(bivector(p,v) for p,v in zip(momenta,polarizations)))
    k4 = F(factorial(4)*single_trace_tensor**2, 2**4*192)
    w_left, w_right = add(p1,scale(-1,p3)), add(p2,scale(-1,p4))
    assert metric(w_left,w_left) == metric(w_right,w_right) == 0
    residue = -F(metric(w_left,w_right)**2,32)
    assert k4/(s*u) == residue
    return s, t, u, single_trace_tensor, k4, residue

def quartic_check(image):
    # Four momentum directions are e1..e4. The rows give the vectors
    # x_i = e^image[i]. b_i are ordered spectator one-forms.
    assert all(i != j for i,j in enumerate(image))
    alternating_sum = 0
    for n in range(5):
        for subset in combinations(range(4), n):
            m = [[int(j in subset and image[j] == i) for j in range(4)] for i in range(4)]
            alternating_sum += (-1)**(4-n)*(2*trace(m,m,m,m)-trace(m,m)**2)
    literal_c4 = determinant([basis(4,j) for j in image])
    # Holomorphic a5; spectator b5,t followed by k1,b1,...,k4,b4.
    assert sign([4,9,10,0,5,1,6,2,7,3,8]) == 1
    assert F(alternating_sum, 16*literal_c4) == F(-1,2)
    return literal_c4, alternating_sum

def cubic_check():
    a1,k2,a2,k3,a3 = (basis(5,i) for i in range(5))
    forms = (a1,a2,a3)
    momenta = (scale(-1,add(k2,k3)), k2, k3)
    reads = [determinant([forms[i],momenta[j],forms[j],momenta[k],forms[k]])
             for i,j,k in permutations(range(3))]
    assert reads == [1]*6
    assert determinant([momenta[0],momenta[1],*forms]) == -1
    return F(sum(reads),6)

def spin_and_magnetic_check():
    # gamma(e) = 2 iota, gamma(f) = exterior product. On a form monomial
    # gamma(e)gamma(f)-1 is +1 for an empty bit and -1 for an occupied bit.
    for mask in range(32):
        blades = [1 - 2*((mask >> j) & 1) for j in range(5)]
        gamma_t = (-1)**mask.bit_count()
        assert prod(blades) * gamma_t == 1
    assert ((-1j)**5)*1j*(-1)**10 == 1
    assert F(1,2*factorial(3)*factorial(4)**2) == F(1,48*144)
    assert F(factorial(3)*factorial(4)**2,144**2) == F(1,6)
    assert F(factorial(3)*2**4*24,6) == 384
    assert 192*F(1,9*2**13) == F(1,384)
    frame_order = [2,7,3,8,4,9,1,6,0,5]
    assert sign(frame_order)*(-2)**5*F(1,16) == -2
    assert (-2)**6 == 64
    return 32

def bf_check():
    k1,k2 = (1,0),(0,1)
    x1,x2,a = (0,1),(1,0),(1,0)
    q = scale(-1,add(k1,k2))
    classical = dot(x1,k2)*dot(x2,a)-dot(x2,k1)*dot(x1,a)
    package = dot(x1,q)*dot(x2,a)-dot(x2,q)*dot(x1,a)
    assert (classical,package) == (1,-1)
    return classical,package

if __name__ == "__main__":
    for strength,shear in ((1,0),(3,2),(-2,5)):
        s,t,u,tensor,k4,residue = einstein_check(strength,shear)
        print(f"pole (s,t,u)=({s},{t},{u}), t8={tensor}, K4={k4}, both residues={residue}")
    for direction in ((1,0,3,2),(1,2,3,0)):
        c4,raw = quartic_check(direction)
        print(f"quintic x={direction}, c4={c4}, raw={raw}, raw/(16*c4)={F(raw,16*c4)}")
    print(f"polarized CFF/6 on interleaved J: {cubic_check()}")
    print(f"oriented Clifford volume +1 on {spin_and_magnetic_check()} states; magnetic conversions checked")
    print(f"classical,package BF: {bf_check()}")
