"""
07_modelA_sector.py -- enumeration of the local ghost-number-one sector of Model A at two-loop order.

Bookkeeping (three dimensions, canonical kinetic terms):
   field      dim    ghost   spinor   charge   C-parity (of the neutral bilinear it enters, see text)
   phi,phib   1/2    0       no       +-1
   psi,psib   1      0       yes      +-1
   A_mu       1/2    0       vector   0        odd
   lambda     1      0       yes      0
   c          -1/2   1       no       0        odd      (gauge ghost,  s A = d c)
   xi         -1/2   1       yes      0                 (constant supersymmetry ghost,  s phi = xibar psi)
   e          1/2                                        (coupling)
   d_mu       1

Loop counting: rescaling all fields and c by 1/e gives S = S~/e^2 with xi unrescaled, so an L-loop term
with n_f fields (c counted, xi not) carries e^(2(L-1)+n_f).  For L = 2 and total dimension 3:

        sum_fields (dim + 1/2)  -  n_xi/2  +  (number of derivatives)  =  2 .

The script lists all antifield-independent monomial types of ghost number one obeying this, and marks the
ones that are neutral and can form a Lorentz scalar.  (Antifield-dependent terms are not enumerated.)
"""
from fractions import Fraction as Fr
from itertools import combinations_with_replacement

F = {  # name: (weight = dim+1/2, ghost, spinor, charge)
    'phi': (Fr(1), 0, 0, 1), 'phib': (Fr(1), 0, 0, -1),
    'psi': (Fr(3, 2), 0, 1, 1), 'psib': (Fr(3, 2), 0, 1, -1),
    'A': (Fr(1), 0, 0, 0), 'lam': (Fr(3, 2), 0, 1, 0),
    'c': (Fr(0), 1, 0, 0),
}
names = list(F)
found = []
for n_xi in (0, 1):
    for nf in range(1, 5):
        for combo in combinations_with_replacement(names, nf):
            gh = sum(F[f][1] for f in combo) + n_xi
            if gh != 1:
                continue
            w = sum(F[f][0] for f in combo) - Fr(n_xi, 2)
            nder = Fr(2) - w
            if nder < 0 or nder.denominator != 1:
                continue
            nder = int(nder)
            charge = sum(F[f][3] for f in combo)
            nspin = sum(F[f][2] for f in combo) + n_xi
            nvec = combo.count('A') + nder
            # Lorentz scalar: even number of spinors; with spinor bilinears any number of vector indices can be
            # absorbed by gamma matrices, without spinors the number of vector indices must be even
            lorentz = (nspin % 2 == 0) and (nspin > 0 or nvec % 2 == 0)
            if combo.count('c') == 2:
                continue
            found.append((n_xi, combo, nder, charge, lorentz))

print("ghost-number-one monomial types at two loops (dimension 3), antifield independent:")
print("  %-4s %-22s %-6s %-7s %-8s" % ("xi", "fields", "#der", "charge", "Lorentz"))
keep = []
for n_xi, combo, nder, charge, lorentz in found:
    okk = (charge == 0 and lorentz)
    print("  %-4d %-22s %-6d %-7d %-8s %s" % (n_xi, " ".join(combo), nder, charge, lorentz, "<-- candidate" if okk else ""))
    if okk:
        keep.append((n_xi, combo, nder))
print("\ncandidates (neutral Lorentz scalars), each with coefficient e^(n_f+2):")
for k in keep:
    print("   ", ("xi " if k[0] else "") + " ".join(k[1]) + (" d" * k[2]))
print("""
Reading (see REPORT section 5.1):
   xi psi phib (+h.c.)   = s0 of  e^4 phibar phi          [the term found in the continued schemes]
   xi lam A  and  c A d  = the two pieces of s0 of e^4 A^2/2   [absent: gauge invariance / shift argument]
   xi lam d,  c d d      = total derivatives
   c phi phib, c A A     = odd under charge conjugation: excluded
""")
