"""Exact strict-frame SUSY closure on every ordered vector-index pair.

All vector-index pairs use the same two source spinors and commuting ghost.
The commutator uses the vielbein and three-form variations directly.
The E operand comes from the unmodified A5 source-sewing replay.
"""
from fractions import Fraction as F
from functools import cache
from itertools import combinations
from pathlib import Path
from time import process_time
import sys
import numpy as np

sys.dont_write_bytecode = True
start = process_time()
a5_dir = Path(__file__).resolve().parent.parents[2] / "loop" / "two-loop-A" / "work"
sys.path.insert(0, str(a5_dir))
from physical_gravitino_cut import G, SIG, EYE, antisym
from A0005_source_sewing import kinetic_source

axes = range(11)
ix = np.arange(32, dtype=np.int64)
w = (ix*7 + (ix//3)*7 + 3) % 13 - 6
q = (ix*5 + ix//2) % 11 - 4
h = (ix*3 + ix//3) % 7 - 3
C = EYE
for a in range(5,10):
    C = C @ G[a]
assert np.array_equal(C @ C, -EYE) and np.array_equal(C.T, -C)
bar = w @ C
def evaluate(mu,nu):
    # The image of K(p) is transverse. Use e_0 when the source is axial at e_1.
    axis = 1 if nu != 1 else 0
    p = [int(a == axis) for a in axes]
    # The BV right covector is h. The vector-spinor RS output is C h.
    # Carry nine times the field to keep all matrix arithmetic integral.
    k = C @ h
    u = [9*(n==nu)*SIG[nu]*(G[axis] @ k) - SIG[n]*SIG[nu]*(G[n] @ G[nu] @ G[axis] @ k)
         if n!=axis else np.zeros_like(k) for n in axes]
    for m in axes:
        Ku = sum((antisym((m,axis,n)) @ u[n] for n in axes), np.zeros_like(k))
        assert np.array_equal(Ku,9*(m==nu)*k)

    @cache
    def gamma_down(I):
        s = 1
        for j in I:
            s *= SIG[j]
        return s * antisym(I)

    @cache
    def viel(m,a):
        return int(bar @ gamma_down((a,)) @ u[m])

    @cache
    def three(a,b,c):
        return -sum(int(bar @ gamma_down((i,j)) @ u[n])
                    for i,j,n in ((a,b,c),(b,c,a),(c,a,b)))

    def four(I):
        return sum((-1)**j * p[a] * three(*I[:j],*I[j+1:]) for j,a in enumerate(I) if p[a])

    # omega_{mab} = (d_b e_{ma}-d_m e_{ba}+d_m e_{ab}-d_a e_{mb}
    #                -d_a e_{bm}+d_b e_{am})/2 in the background frame.
    spin = F(0)
    for a,b in combinations(axes,2):
        om = (p[b]*viel(mu,a) - p[mu]*viel(b,a) + p[mu]*viel(a,b)
              - p[a]*viel(mu,b) - p[a]*viel(b,mu) + p[b]*viel(a,mu))
        spin += F(om * int(q @ antisym((a,b)) @ w),16*9)
    flux = F(0)
    for I in combinations(axes,4):
        dF = four(I)
        if not dF:
            continue
        five = SIG[mu]*int(q @ antisym(I+(mu,)) @ w)
        flux += F(dF*five,48*9)
        if mu in I:
            pos=I.index(mu)
            J=I[:pos]+I[pos+1:]
            flux -= F(dF*(-1)**pos * int(q @ antisym(J) @ w),24*9)

    comm = -2*(spin+flux)
    translation = -F(int(bar @ G[axis] @ w)*int(q @ u[mu]),4*9)
    # delta^S_{epsilon.psi} psi_mu = partial_mu(epsilon^a psi_a) on this jet.
    induced_susy = F(p[mu]*sum(int(bar @ G[a] @ w)*int(q @ u[a]) for a in axes),4*9)
    return comm - translation - induced_susy, induced_susy


def load_archived_evaluator():
    # The public driver returns three samples. Retain its local value callable
    # at its return to evaluate the original code on the other vector pairs.
    saved = []
    def on_return(frame,event,arg):
        if event == "return" and frame.f_code is kinetic_source.__code__:
            saved.append(frame.f_locals["value"])
    previous = sys.getprofile()
    sys.setprofile(on_return)
    try:
        references = kinetic_source()[0]
    finally:
        sys.setprofile(previous)
    assert len(saved) == 1
    value = saved[0]
    archived_pairs = ((0,0),(0,6),(3,4))
    assert [value(m,n,q,h) for m,n in archived_pairs] == list(map(F,references))
    return value

def main():
    value = load_archived_evaluator()
    totals = [0,0,0,0]
    by_axis = {}
    minimum = None
    maximum = None
    for nu in axes:
        axis = 1 if nu != 1 else 0
        for mu in axes:
            lhs, induced_susy = evaluate(mu,nu)
            rhs = value(mu,nu,q,h)
            ok = lhs == rhs
            flipped = lhs + rhs
            totals[0] += 1
            totals[1] += ok
            totals[2] += (flipped != 0)
            totals[3] += (induced_susy != 0)
            by_axis[axis] = by_axis.get(axis,0) + 1
            if not ok:
                print("MISMATCH",mu,nu,lhs,rhs,"residual",lhs-rhs)
            if not flipped:
                print("blind sign control",mu,nu)
            minimum = rhs if minimum is None else min(minimum,rhs)
            maximum = rhs if maximum is None else max(maximum,rhs)
    checked,agreed,flips,gauge_reads = totals
    print(f"checked={checked} agreed={agreed} mismatched={checked-agreed} "
          f"nonzero_sign_flip={flips} nonzero_induced_SUSY={gauge_reads}")
    print(f"by momentum axis {by_axis}; minimum E={minimum}, maximum E={maximum}")
    print(f"CPU seconds {process_time()-start:.3f}")
    assert checked == 121 and agreed == checked

if __name__ == "__main__":
    main()
