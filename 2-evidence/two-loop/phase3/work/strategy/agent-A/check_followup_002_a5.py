"""Exact strict-frame SUSY closure on one off-shell gravitino jet.

The three measured source polarizations use the same momentum and ghost.
The commutator uses the vielbein and three-form variations directly.
The E operand comes from the unmodified A5 source-sewing replay.
"""
from fractions import Fraction as F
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
p = [int(a == 1) for a in axes]
def evaluate(mu,nu):
    # The BV right covector is h. The vector-spinor RS output is C h.
    # Carry nine times the field to keep all matrix arithmetic integral.
    k = C @ h
    u = [9*(n==nu)*SIG[nu]*(G[1] @ k) - SIG[n]*SIG[nu]*(G[n] @ G[nu] @ G[1] @ k)
         if n!=1 else np.zeros_like(k) for n in axes]
    for m in axes:
        Ku = sum((antisym((m,1,n)) @ u[n] for n in axes), np.zeros_like(k))
        assert np.array_equal(Ku,9*(m==nu)*k)

    def gamma_down(I):
        s = 1
        for j in I:
            s *= SIG[j]
        return s * antisym(I)

    def viel(m,a):
        return int(bar @ gamma_down((a,)) @ u[m])

    def three(a,b,c):
        return -sum(int(bar @ gamma_down((i,j)) @ u[n])
                    for i,j,n in ((a,b,c),(b,c,a),(c,a,b)))

    def four(I):
        return sum((-1)**j * p[a] * three(*I[:j],*I[j+1:]) for j,a in enumerate(I))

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
    translation = -F(int(bar @ G[1] @ w)*int(q @ u[mu]),4*9)
    gauge_subtracted = comm - translation
    return spin,flux,comm,translation,gauge_subtracted

archived = [F(v) for v in kinetic_source()[0]]
for (mu,nu), expected in zip(((0,0),(0,6),(3,4)),archived):
    spin,flux,comm,gauge,result = evaluate(mu,nu)
    print(f"({mu},{nu}): spin={spin} flux={flux} comm={comm} gauge={gauge} "
          f"comm-gauge={result} E={expected} residual={result-expected} flipped={result+expected}")
    assert result==expected and result+expected!=0
print(f"CPU seconds {process_time()-start:.3f}")
