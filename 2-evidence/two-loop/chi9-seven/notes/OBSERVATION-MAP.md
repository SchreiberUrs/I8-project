# Detector return and why the rebuilt cut tensors do not settle it

CHI9 (4) defines the target as im(E)/(E D C^0_local), with the BV-valence-ten truncation understood. Its rows include negative-charge equations, the gauge and soft identities used in the proof, and lower-curvature insertion/Wess-Zumino terms. The domain in the denominator is local. Rational Ward primitives on generic momentum charts do not enlarge that domain.

A seven-field separator ell for the complete block [J7 U7] would prove failure of the seven-field global Ward extension. It would not, by itself, prove a nonzero detector class. To obtain that conclusion one must transport the actual residual, its representative changes, and their higher attachments to E. In matrix language one needs either:

* a chain-compatible map from the coupled extension presentation to the observation presentation, and a nonzero image of the actual class; or
* directly a rational covector psi with psi M_E=0 and psi o_E != 0 for the complete local image M_E=E D.

A covector in a seven-field cokernel dual has no automatic pushforward to the detector dual. The direction and representative compatibility of the map matter. If a computation purports to use ell as a detector covector, it must exhibit the required factorization through the observation rows and check the local-boundary annihilation.

The lower-choice space is the kernel of the entire homogeneous system through six fields. Its columns must be propagated by D, not merely by the free Ward differential. A block presentation, before the observation quotient, therefore has the schematic rows

    J7 u + U7 h                         = a7,
    J8 v + K87 u + K8h h               = a8,
    J9 w + K98 v + K97 u + K9h h       = a9.

This notation suppresses the ghost, gauge and Wess-Zumino rows and is not a claim that the physical arity filtration equals BV valence. The latter rows and the stationary/pair comparison must be supplied when constructing M_E. Holding h fixed or discarding K87 and K97 changes the problem.

Two potential shortcuts were considered and rejected. First, the seven-field class vanishes after localization at a nonzero momentum pairing, but that does not prove membership in the image of local counterterms after E. For example, over Q[x], the map b -> x^2 b has source x. Both become visible on D(x), yet x is not in the image of polynomial b. Keeping the local domain is decisive. Second, a bound on momentum-span growth under two cubic attachments would not control E: its resolved soft and insertion rows see normal jets, and mixed-soft seven-field strata can have hard rank three before two splittings. No faithful-support or attachment-annihilation theorem for those rows has been established here.

The public 430-dimensional joint-kernel certificate says that Lambda D annihilates already joint, positive upper tensors. It neither identifies arbitrary lower defects with such tensors nor supplies the missing local-boundary image. The classical core replay remains a check of that audited statement, not a return map for the reconstructed seven-field polar data.
