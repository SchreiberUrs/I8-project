# Exact dimensions of the three candidate charge-family groups

Read 15:56 joint-kernel/coinvariant isomorphism and permutation cutoff. On G=Gr(2,5) the alternating module before the two plane conservation equations is the m-th exterior power of the positive-degree polynomial ring in two variables. The two sums are an invariant regular sequence (15:47) transforming as the two linear momentum coordinates, so the exact torus character after conservation is
    ch(N_alt)=(1-x)(1-y) [z^m] product_(i,j>=0,i+j>0)(1+z x^i y^j).
This includes all soft tuples. The multiplicity of the Schur module of highest weight (a,b) is its coefficient of x^a y^b after multiplication by 1-y/x. For the three candidate groups plug M=m-2+2(n+k), then (a,b)=(M,M),(M-1,M-4),(M-5,M-5) for k=0,1,2 respectively. These dimensions are on the sheaf-cohomology page, prior to possible differentials.

Exact integer counts in order k=0,1,2, giving (balanced m=2n+3 ; source m=2n+4):
    n=1  (0,1,1 ; 0,1,0)
    n=2  (5,6,0 ; 2,3,1)
    n=3  (15,31,6 ; 9,11,1)
    n=4  (49,75,8 ; 9,17,3)
    n=5  (53,98,13 ; 12,12,0)
    n=6  (42,54,5 ; 1,2,1)
    n=7  (10,11,1 ; 1,0,0)
    n=8  (0,0,0 ; 0,0,0).
For larger n both triples vanish by the lower bound at 15:56. Replay: put T=2m+4n-4 and let L(j) be the sum of the j smallest positive monomial degrees with multiplicity d+1 in degree d. Initialize weights w[0,0,0]=1. In increasing total monomial degree enumerate each monomial (i,j) through degree T-L(m-1). For each descend in number of chosen monomials r and add the table for r-1 shifted by (i,j) to the table for r. Terms of total degree above T-L(m-r) cannot contribute. Take the last table and multiply by (1-x)(1-y)(1-y/x). Truncations only discard assignments impossible even after ignoring previous choices. Binomial products and subtractions were evaluated with integer arithmetic.

The only possible higher differentials among invariant candidates are from k=0 to 1 and from 1 to 2, increasing Grassmannian degree by three and lowering the charge position by two. In particular at n=7 the sole resonant-source projective group is one-dimensional in total degree -14 and survives. At n=1 the six-point source has only the middle group and no exceptional degree-zero ambiguity, whereas the five-point balanced tensor has one possible one-dimensional transgression onto its degree-zero class. The n=8 balanced full invariant charge sequence is already exact. These results do not compute the cubic CE differential. They determine the finite possible intermediate charge-descent obstructions more sharply than dimension bounds alone. c symbolic. Next calculate the mixed charge/CE descent or isolate genuine physical input to its remaining coboundary test. Regular checkpoint 16:38:07 UTC.