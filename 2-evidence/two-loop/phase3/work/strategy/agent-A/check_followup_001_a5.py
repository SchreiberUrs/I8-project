"""Replay an archived strict E polarization and check it can be fed by a free RS equation."""
from fractions import Fraction
from pathlib import Path
from time import process_time
import sys
import numpy as np

start = process_time()
sys.dont_write_bytecode = True
agent_dir = Path(__file__).resolve().parent
a5_dir = agent_dir.parents[2] / "loop" / "two-loop-A" / "work"
sys.path.insert(0, str(a5_dir))
from A0005_source_sewing import kinetic_source
from physical_gravitino_cut import G, SIG

values, mixed = kinetic_source()
assert [Fraction(v) for v in values] == [Fraction(681,2), Fraction(-16639,36), Fraction(-853,2)]
assert Fraction(mixed) == Fraction(681,2)
indices = np.arange(32,dtype=np.int64)
h = (indices*3 + indices//3) % 7 - 3
# Covector psi_n at p=e_1, with 9 times the transverse inverse used to
# avoid fractions. The output should be 9 h on mu=0 alone. Conventions
# here omit the common charge matrix and Fourier/action normalization.
psi = []
for n in range(11):
    out = 9*(n==0)*(G[1] @ h) - SIG[n]*SIG[0]*(G[n] @ G[0] @ G[1] @ h)
    psi.append(out if n!=1 else np.zeros_like(h))
for m in range(11):
    result = sum((G[m] @ G[1] @ G[n] @ psi[n] for n in range(11)
                  if len({m,1,n})==3),np.zeros_like(h))
    assert np.array_equal(result,9*int(m==0)*h)
print("Three E coefficients:", values, "gauge-shift coefficient before factor 2:",mixed)
print("A transverse preimage for the stripped (mu=0) right spinor passed on all 11 x 32 entries.")
print("This tests one open-algebra operand, not the SUSY commutator or master equation.")
print(f"CPU seconds {process_time()-start:.3f}")