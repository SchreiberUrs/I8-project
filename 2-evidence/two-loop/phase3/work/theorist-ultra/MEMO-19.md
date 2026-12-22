# Memo 19. A light-cone formula for the charged leg and an exact integrated hard-centre check

20 November 2026. On the released one-gravitino lift the eight neutral vertices have the simple physical operator in Memo 18. I now have its charged companion, including its normalization. For a fixed polarization the charged vertex depends *quadratically* on a single nine-dimensional relative transverse vector. The first-normal coefficient is linear, so the four neutral insertion times on an ordinary five-wave line can be integrated by their ordered means. I test the resulting one-dimensional integral against the full covariant gravitino and three-form vertices, on 16 field components of an actual hard-centre split and after all 120 orderings. This computes physical matrix elements with regular external testers. Nonconserved open ends additionally require the gauge pieces of Memo 17. Light-cone superspace cubic vertices for eleven-dimensional supergravity occur in [Metsaev, arXiv:hep-th/0410239](https://arxiv.org/abs/hep-th/0410239). Below I give the matrix formula in the signs of the covariant calculation.

## Two Clifford actions on the space of transfers

Use the null screen of Memo 18. Write \(k_L=p_L^+\), \(k_R=p_R^+\), \(k_C=h^+=k_R-k_L\), all nonzero. Boost the physical charged polarization to its base screen. The signed input momentum of that external wave in the Ward equation is \(-h\). Put
\[
 k_X=-k_C,\qquad k_E=k_L k_R k_C,\qquad w=p_{R,\perp}-(k_R/k_C)h_\perp .
\]
The three null conditions imply \(w^2=0\). For a homogeneous operator \(T:S_R\longrightarrow S_L\), let \(L_\chi T=Q_\chi^{(k_L)}T\), \(R_\chi T=(-1)^{|T|}TQ_\chi^{(k_R)}\). Left and right anticommute. The two sets
\[
             D_\chi=L_\chi-R_\chi,\qquad E_\chi=k_R L_\chi-k_L R_\chi
\]
mutually anticommute and have the screen quadratic form at \(k_X,k_E\), respectively. The kinematical Ward identity acts on the external state by \(D\). The dynamical identity sets \(E_{\gamma(w)\chi}T=0\) for every screen spinor \(\chi\). Indeed the class of \(\gamma(e_4)\chi\) modulo the null slash at a momentum \(p\) is that of \(-\gamma(p_\perp)\chi/p^+\). Subtract the charged transverse velocity from each internal velocity in this identity.

The 16-variable spin module \(\mathrm{Hom}(S_R,S_L)\) is the product of the two 8-variable Clifford modules for \(D,E\). For nonzero \(w\) the eight independent spinors in \(\mathrm{im}\,\gamma(w)=\ker\gamma(w)\) annihilate a unique line in the relative \(E\)-module. The physical transverse graviton \(H=w\otimes w\) spans it. It is traceless, and its linear SUSY transform is proportional to \(w\otimes\gamma(w)\gamma(e_4)\chi\). This vanishes on that eight-plane. Thus the cubic is determined as the tensor product of the external state with this relative graviton, up to one scalar for the three longitudinal momenta. The Clifford product is equivariant for transverse \(\mathrm{Spin}(9,\mathbb C)\): the action implementing its quadratic-space transformations is unique up to a scalar on the irreducible module, and this connected semisimple group has no scalar character. It is transitive on nonzero null \(w\). Polynomial continuation includes \(w=0\) in the component identity. Locality or direct comparison of the regular component expressions also continues the identity along null first-order deformations.

## Exterior coordinates and normalization

Label the kinematical screen spinors by their four-bit exterior masks. Use creation masks \(0,1,2,4,8,3,5,9\), in this order, with the eight complementary masks as annihilation generators. At every momentum the vacuum is \(C=e_1e_2e_3\) in the screen. Write \(E_I(k)\) for the increasing creation word on this vacuum; \(E_I(k)=k^{\lceil |I|/2\rceil}E_I(1)\) in the physical field components. The anticommutator of a creation mode with its own complementary mode at \(k=1\) is \(1/4\) times the sign list \((-,-,+,-,+,+,-,+)\). The program constructs and inverts all 256 states by sparse rational elimination.

Let \(P_Z^{(k)}\) be the exterior coordinate polynomial of a physical state \(Z\) in this basis. In \(\mathrm{Hom}\), choose the joint vacuum \(V\) which sends the completely occupied right state to the left vacuum and kills all other right basis states. Represent the left and right creators by exterior variables \(l_i,r_i\) in that order. The two substitutions give the explicit ordinary cubic
\[
 T_X=-{k_R^2 k_C^4\over1024k_L^2}\,
 P_X^{(-k_C)}(l-r)\,
 P_{w\otimes w}^{(k_L k_R k_C)}(k_R l-k_L r)\ V .
\]
The monomial \(l_I r_J V\) sends the right state with mask \(J^c\) to the left state \(I\) times the exterior orientation of \((J,J^c)\). This prescription includes a fermionic external polarization without changing the factor.

For the normalization take \(h=k_C e_4,\ w=e_0,\ X=e_1e_2e_3\). At unit longitudinal momentum \(E_{255}=f_1f_2f_3/2048\) and \(E_{226}=(e_0\otimes e_0)/16\). For the incoming screen field \(E_{255}(1)\), the stress vertex has transverse output \(-k_C^2(e_0\otimes e_0)/(1024k_L^2)\): its symmetric tensor is \(-k_C(e_4\otimes p_R+p_R\otimes e_4)/2048\) before projection, and the left frame projects these factors to \(-e_0/k_L\) and \(-k_C e_0/k_L\). Comparing the all-left term of the relative mask 226 fixes the displayed scalar for arbitrary longitudinal momenta. The direct component program tests three charged form polarizations across five signed ratios of \(k_L,k_R\). On each of the eight released charged spin polarizations the direct covariant \(H\psi\psi\) and \(C\psi\psi\) cubics agree with the formula on all 128 bosonic basis states of the other input.

## Integrating a five-wave physical line

Write \(u\) for the number of neutral insertions left of the charged leg and \(v=4-u\) for the number right of it. Ordered proper times are the tail sums of the six simplex coordinates. If the charged time is \(t\), \(k_L=-tk_C,\ k_R=(1-t)k_C\). Neutral transfer matrices in unit component coordinates depend only on \(k\). The charged transverse vector at the strict point is
\[
 w=\sum_{i\ {\rm left}}(1-\alpha_i)h_i-\sum_{j\ {\rm right}}\alpha_j h_j .
\]
Adding \(qn\) to every internal momentum adds \(qn\) to \(w\) and leaves all the \(k\)'s unchanged. Hence its physical vertex derivative replaces the relative graviton by \(w\otimes n+n\otimes w\). For constant screen tests the entire remaining dependence on the four neutral times is linear. Conditional on \(t\), replace the \(i\)-th left coefficient by \((1-t)i/(u+1)\) and the \(j\)-th right coefficient by \(-t(v+1-j)/(v+1)\), in the original left-to-right order, starting at 1. The measure becomes \((1-t)^u t^v dt/(u!v!)\). Each surviving component is an exact finite sum of beta moments. For tests with endpoint screen denominators, endpoint regularity must be checked after combination. The replay checks the polynomial divisions explicitly on the components evaluated below.

For the first raw covector fixture, orientation zero and trace axis zero, take the mixed line with labels \(\{1,3,6,7,9\}\), its external spinor at label 9. Supply \(C_R=e_1e_2e_3\). Measure on the left the \(f_i\otimes(e_j\wedge e_4)\) coordinates for \(0\le i,j<4\), using the increasing exterior mask. Each read uses a transverse upper-vector tester and a degree-three spinor in \(\Lambda^3D\). The incoming form is transverse, both testers are invariant under the relevant \(f_4\)-fixing null rotations through first order, and the output reads kill residual gauge. The integrated values are therefore actual entries of the unrestricted covariant chain. The resulting 4-by-4 matrix, with rows ordered by \(i\), is
\[
 \begin{pmatrix}
 4/105&-23/210&-1/42&2/21\\
 0&2/105&0&0\\
 -1/15&11/105&1/30&-2/105\\
 -1/105&13/210&2/35&-1/14
 \end{pmatrix}.
\]
The light-cone calculation and the direct raw vertex/propagator calculation give the same 16 entries. Exactly 66 of the 120 orderings transmit one or more of these entries after integration. At the raw end before the restricted reads, 90 orderings have a nonzero derivative. The direct calculation also gives the complementary five-form line with the same form source and all its outputs retained. For labels \(\{0,2,4,5,8\}\) only 21 orderings survive in that entire derivative column, and the \(e_1e_2e_3\) output is \(23/12096\).

## A momentum selection independent of the fixture directions

The charged gravitino's exterior monomial contains the three creation parameters \(e_1,e_2,e_3\) in each released axis and orientation. Thus the corresponding three diagonal creation differences divide its operator. Every neutral on the left supplies the creation vector \((h_i,0)\), every one on the right supplies \((0,h_j)\). All the other neutral factors are Clifford-orthogonal to these upper-vector creators, including the three diagonal ones. Dependence among the four supplied vectors modulo the differences \((u,-u)\), \(u\in\langle e_1,e_2,e_3\rangle\), kills the *entire physical transfer*, for every neutral polarization. On the upper-form line independence within both separate neutral blocks is necessary. In one fixed assignment of charged species there are 70 four-plus-four partitions. Of their \(70(120)^2=1,008,000\) ordering pairs, at most 400,640 pass these necessary physical conditions; 55 partitions have at least one survivor. The tests concern physical paths, so this bound cannot be applied to an unrestricted covariant junction without its gauge terms.

## Replays and scope

Run Python with bytecode generation disabled. screen_fock.py checks all 4,096 kinematical supercharge columns and the full inverse change of basis. lightcone_cubic.py checks the form cubics. hard_field_transfer.py checks the eight charged spinors. hard_phase.py verifies the one-dimensional integration, and hard_raw_line.py --integrate performs the independent covariant calculation. hard_order_census.py gives the partition counts. Their respective SHA-256 digests are

- screen_fock.py — d2ecb1489c260d2e9f110e8f72e51d8fdf25f44f0afc71ce624381fe3ba696e4
- lightcone_cubic.py — 6afb76ac3cd2aeb461d789ecc7d37bf050e48059cb859d5bbb3d3d2e323c4eb2
- hard_field_transfer.py — b67e2b23b13b4a9a175c74d6648ac29fb863d20431a02fc7d44c4fa6bd2d2251
- hard_phase.py — a85017b3cf82680cb39ce1e31333dd14c301d84934a17a100474bad3d72dfcb6
- hard_raw_line.py — bc0e8309d7a3fca6c4d2c98c32051ae5de053f49ceb876080060fc5bade4d320
- hard_order_census.py — 1bfb2cdaca9f09c382322d64c14fa88355866deda7f27ba267f6967bcab134ef

The charged cubic is an ordinary on-shell field vertex. The full crossed local residue couples the two integrated currents to a nonlinear BV transformation. Its raw unphysical modes, the other source placements, classical stationary returns and the comparison to matched lower data require further calculations.

