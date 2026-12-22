# Multiplication by the seven-wave Gram determinant

The single-Gram cancellation used in CHI9 (12)-(14) is valid in the generated gauge-Ward coefficient module specified by the archived ordinary Euler comparison. This is a module-theoretic check under that comparison, not a generic-momentum numerical test. It does not prove Ward exactness or provide the Ward/BV return.

Let S be the polynomial ring in six eleven-dimensional momenta, put p7=-sum(p1,...,p6), and let R=S/(p1^2,...,p7^2). The retained polynomial Euler-converse proof establishes that R is an integral complete intersection of dimension 59. Its proof projects onto five null momenta: over their sum P with P^2 nonzero, the last momentum lies on a geometrically integral nine-dimensional affine quadric. The exceptional P^2=0, P nonzero locus has dimension at most 58, and P=0 gives at most 50. Unmixedness and generic smoothness exclude further components and nilpotents.

Let E be the generated seven-leg kinetic Euler cokernel before restricting to its gauge-Ward kernel M. The tensor kinetic resolution has local projective dimension at most 4k+t at a prime with k soft legs and t nonsoft null legs. For at least three nonsoft legs, its ambient height is at least 11k+t. For two nonsoft legs the gap remains at least 7k-1. At the all-zero prime the depth lower bound is 66-28=38. Thus E has no nonzero submodule supported on the soft locus. In particular restriction of its submodule M to the all-nonzero-momentum open is injective. On that open the imposed gauge Ward identities select a locally free physical module over the integral ring R. These are precisely the ingredients proved in the retained `sixpoint-polynomial-euler-converse.md`, whose statement is for every fixed multiplicity at least four, despite its historical filename.

Set Delta=det((pi.pj)_{1<=i,j<=6}). It is nonzero in R. For example, in an eleven-dimensional split space with ei.fj=delta_ij, take

    (p1,p2,p3,p4,p5,p6)=(e1,f1,e2,f2,e3,-2 f3),
    p7=-(e1+f1+e2+f2+e3-2 f3).

All seven momenta are null and nonzero, conserve momentum, and Delta=-4. Suppose Delta m=0 in M. On the nonsoft open, multiplication by a nonzero scalar on a locally free module over a domain is injective. Hence m restricts to zero. The injective restriction then gives m=0 globally. The same argument applies after tensoring with the constant rigid-spinor ghost representation, a finite free spectator.

Consequently Q(A32-H-Delta Y)=0 and A32-H=Delta Y, with QA32=Delta Z7 and QH=0, imply QY=Z7. There is no extra Delta-torsion cocycle in this specified coefficient module. This does not identify an arbitrary rational or specialized frame module with M. Any implementation must retain the generated Euler quotient, the gauge kernel, and the free coefficient comparison; a smaller numerical sample space cannot inherit this conclusion automatically.

## Scope of imported inputs

The retained Euler-converse proof uses the actual graviton, gravitino and reducible three-form kinetic complexes, their nonzero-momentum normal forms, the Buchsbaum-Eisenbud acyclicity criterion and Auslander-Buchsbaum. Its conclusion is an ordinary free coefficient statement. It does not supply nonlinear characteristics, homogeneous lower-choice tails, or the detector observation map. The exact Gram fixture is checked separately by the replay.
