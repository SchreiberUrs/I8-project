# Bare cubic curvature admits a polynomial coupled primitive

The missing F at 18:14 now has a primitive on the two relative positive-jet profiles (one quadratic flux and two quadratic tests; affine flux and a quadratic/cubic test pair). Together with 18:12 and 18:14 this fills the separated longitudinal curvature projection for EVERY order, including n=3. This holds for the restricted mixed representatives specified there. c was kept symbolic. No choice of matrix eigenbasis is needed to define the primitive.

Let F(R,u,v)=det(θ_R,θ_u,θ_v), θ_u=tr(C dDu), and ∂(R∧u∧v)=R⊗[u,v]-u⊗[R,v]+v⊗[R,u]. Start the one-cochain with Q(C;R,R;v). The following invariant tensor contraction specifies Q in full. Order five factors as Hessian(R), Hessian(R), Hessian(v), C, C, each with one upper index. Number their lower slots (0,1),(2,3),(4,5),(6),(7). Contract lower slots 0,2,4 with ε^(012)=+1 in that order. In each row attach the five upper indices, in factor order, to the specified lower slots; sum all indices. Multiply by the row coefficient and divide the sum by 270.
    
    coefficient     lower slots for the five uppers
       15           3 5 1 7 6
       50           3 5 6 7 1
     -121           3 6 1 7 5
       30           3 6 7 1 5
      -79           5 6 1 7 3
      -11           5 6 3 7 1
      -30           6 7 1 3 5

Write q for this same expression with independent fields in its first two slots. Its CE output is DQ=q(R,[C,u],v)+q([C,u],R,v)-q(R,[C,v],u)-q([C,v],R,u), with the 18:07 conventions. It has zero affine output. The remaining L=F-DQ is alternating and annihilates ker ∂, as verified below. Choose G_C with ∂*G_C=-L by the fixed rational equivariant splitting of 18:10. Add G_C(R;v3)-G_C(u2;S) to the primitive, where S is the cubic flux jet. Its CE differential contributes L and its affine output is zero by simultaneous infinitesimal C invariance. This also proves polynomial dependence on all eight entries of the traceless matrix, including nilpotent matrices, by construction.

Reproducible exact verification. Use the degree-two divergence-free monomial basis and the 32 ordered triples, ten primitive integral cycles of 18:12. On diagonal C=(a,b,-a-b), each basis vector u has [C,u]=(weight(u)·diag C)u. All tensors above are SL3 invariant contractions. Consequently only ordered basis triples of total weight (1,1,1) need checking on the Cartan. For each of the four projective points (a,b)=(1,0),(0,1),(1,1),(1,-1), verify L(R,u,v)+L(u,R,v)=0 on ALL 210 ordered triples of that weight, including repetitions. Then evaluate L on the ten integral cycles. All 840 alternating relations and 40 cycle reads were checked exactly with common denominator 270. Four projective points determine a binary cubic. Density of conjugates of diagonal C proves the covariant identities everywhere. The cycle matrix was checked by exact fraction-free elimination at 18:12. For independent implementation a Hessian entry of a monomial x^a∂i in lower slots d,j is a_d(a_j-δ_dj) at the origin at degree two.

The seven rows were found by solving the alternating and kernel constraints over the rationals among contractions of three Hessians and two C factors. Substitution back into all 880 unmixed equations passed. Thus the earlier nonzero physical read and the failed ordinary-boundary-only test are both consistent with a regular coupled primitive. The result controls the named positive-jet projection and affine output. Next extend the one-cochain to arbitrary transverse jets and compute its full CE differential, especially terms with undifferentiated flux y=Y(0); apply the 17:54 divided-flux contact while checking its Ward projections. Global stationary comparison and the natural superspace lift remain open. Next regular checkpoint 20:38:07 UTC.