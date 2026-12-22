"""
20_three_point_structures.py -- all covariant and all supersymmetric three-point structures of the minimal
supergravity multiplet, by spinor degree D = 2 x (momentum degree), at one point of the three-point kinematics,
and their symmetry under exchange of legs.  Bears on S1 (cubic vertices), S2 (seed), S4 (valence three), and on
the proviso of the weight counting (no cubic coupling of relative weight 1 or 3).

Exactness: kernels are computed over the prime field F_P, then every supersymmetric structure is lifted to
rationals and verified exactly (supersymmetry, stabilizer invariance, behaviour under permutations).
"""
import time
from seeds_common import *

print("three-point kinematics on the isotropic plane L:  h_1 = %s, h_2 = %s" % ([str(x) for x in H[0][:2]], [str(x) for x in H[1][:2]]))
print("stabilizer of the configuration in so(5) + dilatation: dimension %d (boost + %d nilpotent generators)" % (len(STAB), len(NIL)))
print("little-group weights of (z_1, z_2): %s;  spinor weights: %s" % ([str(x) for x in WZ[0]], [str(x) for x in WG]))
print()
print(" D   momentum   relative   monomials  covariant   super-     exchange of legs 1,2   3-cycle   allowed for one")
print("     degree     weight                structures  symmetric  (eigenvalue)                     multiplet")
ok = True
table = {}
for D in range(0, 20, 2):
    mons, K = invariant_space(D, 0, 0, None)
    nI = K.shape[0] if len(mons) else 0
    structs = susy_structure(D) if nI else []
    line = "%2d   %-8s   %-8s   %5d      %3d         %d" % (D, Fr(D, 2), Fr(D, 2) - 2, len(mons), nI, len(structs))
    allowed = 0
    for F in structs:
        ev = []
        for tau in ((1, 0, 2), (1, 2, 0)):
            Gt = apply_perm(F, tau)
            k0 = next(iter(F))
            ratio = Gt.get(k0, 0) / F[k0]
            good = len(Gt) == len(F) and all(Gt.get(k, 0) == ratio * v for k, v in F.items())
            ok = ok and good
            ev.append(ratio)
        a = ev[0] == -1 and ev[1] == 1
        allowed += a
        line += "          %+d                     %+d        %s" % (ev[0], ev[1], "yes" if a else "no (wrong statistics)")
    table[D] = (len(mons), nI, len(structs), allowed)
    print(line)
print()
exp = {4: 1, 6: 0, 8: 1, 10: 0, 12: 0, 14: 0, 16: 0, 18: 0}
got = {D: table[D][3] for D in exp}
print("allowed supersymmetric cubic structures by momentum degree:", {str(Fr(D, 2)): v for D, v in got.items()})
print("""
Reading (momentum degree d, relative weight r = d - 2):
  d = 2: one structure, the classical cubic of S_0.
  d = 4: one structure, the cubic seed of S_1 (weight 2).
  d = 3 and d = 5 (weights 1 and 3): one supersymmetric structure each, symmetric where antisymmetry is required.
         A single supergravity multiplet has no cubic coupling of weight 1 or 3.
  d = 6: none.  A second-order term S_2 or H_2 has no cubic part.
  d = 7, 8: none (no covariant structure exists above D = 12).  S_3 has no cubic part.
  The largest total fibre weight of a supersymmetric structure is 5 = 2m - 1 at m = 3; a covariant structure of
  weight 6 = 2m exists and is not supersymmetric.""")
# ghost number one at three points: monomials and covariant structures with one supersymmetry ghost
print()
print("three-point tensors with one supersymmetry ghost (spinor degree D of the fields, D = D0 + 1):")
print("  D    weight of the ghost-zero partner   monomials (eps_1, eps_2)   covariant structures (eps_1, eps_2)")
gh1 = {}
for D in (9, 11, 13, 15, 17, 19):
    nm, ni = [], []
    for (g1, g2) in ((1, 0), (0, 1)):
        mons, K = invariant_space(D, g1, g2)
        nm.append(len(mons)); ni.append(K.shape[0] if len(mons) else 0)
    gh1[D] = (nm, ni)
    print("  %2d   %-34s %-26s %s" % (D, Fr(D - 1, 2) - 2, tuple(nm), tuple(ni)))
print("  The fields carry total fibre weight at most 6 and the ghost at most 1; a tensor of degree D needs D/2.")
print("  So there is no three-point tensor with one supersymmetry ghost at D >= 15: the candidate space at weight")
print("  six (D = 17) is zero at three fields, before any cohomology is taken.")
ok = ok and gh1[17] == ([0, 0], [0, 0]) and gh1[15] == ([0, 0], [0, 0]) and gh1[19] == ([0, 0], [0, 0])
ok = ok and got == exp and table[12][1] == 1 and table[12][2] == 0 and table[10][2] == 1
print("ALL CHECKS PASSED" if ok else "SOME CHECK FAILED")
