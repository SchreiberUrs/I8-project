# The auxiliary Hessian of minimally ghost-shifted component CJS

**Verdict. The component auxiliary Hessian and its finite-fibre determinant both depend on retained fields in the cyclic polarization below.** Two independent retained scalar directions give nonzero logarithmic derivatives. The measure factor is an ultralocal one-loop contact. On the holomorphic potential/vector modes underlying the proposed ten-leg test, its normalized determinant is identically one. The actual two-loop Ward obstruction includes other diagrams and the matched one-loop data. This calculation determines neither its value nor its transport.

The positive-exponential convention gives $\Delta S_{\rm eff}^{(1)}=+\hbar\log J$ per finite site. In the selected scalar coordinates $x,y$ the linear term is
\[
 \log J=\frac{23115}{43}x+\frac{929795}{1806}y+O((x,y)^2).
\]
The continuum trace multiplies the associated density by a coincident-point factor. These coefficients specify a polarization and a flat Darboux half-density; they are not regulator-independent anomaly coefficients. The 10D constant-Hessian control and the field-dependent finite BV control passed through the same determinant routines.

## 1. The source, the minimal ghost, and all algebraic pairs

I use Michishita's component master action before gauge fixing in strict complexified eleven dimensions. The variables are a frame $e_\mu{}^a$ (121), gravitino $\psi_\mu$ (352), three-form $C$ (165), local Lorentz ghost $\lambda$ (55), diffeomorphism ghost $c$ (11), commuting SUSY ghost $w$ (32), and form ghosts $c_2,c_1,c_0$ (55,11,1). There is a Darboux dual $K$ for each variable. This gives 1,606 BV coordinates. The 55 Lorentz directions account for the antisymmetric frame redundancy of the 66-component metric. Nonminimal gauge-fixing doublets can be adjoined as independent constant quadratic pairs. The kinetic, Pauli and gauge transformations are eqs. (2.1)–(2.9); the ghost bracket and open-algebra tensor are (3.15)–(3.22); the relevant master terms are (4.9), (4.15)–(4.16), (4.19)–(4.20), (4.31)–(4.32). [Michishita, arXiv:1606.08171v2](https://arxiv.org/html/1606.08171v2)

Choose the complex frame $b_1,\ldots,b_5,z_1,\ldots,z_5,t$ with $g(b_i,z_j)=\delta_{ij}$, $g(t,t)=1$. Here $b_i$ are the five $Q$-exact antiholomorphic directions; $z_i$ are holomorphic. In $S=\Lambda^\bullet\mathbb C^5{}^*$ let $\Gamma_{b_i}=2\iota_i,\ \Gamma_{z_i}=\epsilon^i\wedge,\ \Gamma_t=(-1)^{\deg}$ and $Q=1$. For degrees $k$, $B(s_k,t)=[(-1)^{k(k+1)/2}s_k\wedge t]_5$. Spinor coordinates below use exterior-basis masks, starting at bit 0. Expand $w$ around $Q$. Constant factors are fixed by using $(i/4)\psi$ for the spinor appearing in the frame and three-form variations and $2w$ for the SUSY target coordinate in the matter block. The covectors are dual to the scaled coordinates. Ghost-constraint rows and the symmetric open-algebra block can be multiplied by nonzero fixed constants as documented in the code; these cancel in all normalized determinants.

At zero spacetime derivative, three matrices describe the full quadratic form. Write $\beta_I(w,u)=B(w,\Gamma_Iu)$.

| Matrix | Inputs and outputs | Rank over $\mathbb Q$ |
|---|---|---:|
| $N_0$ before restricting rows and columns | $u=\delta w\longmapsto(\beta^\mu(Q,u),\beta_{\mu\nu}(Q,u))$ in diffeomorphism and two-form ghosts | 16 |
| $C_0$ | $(\lambda,\psi)\longmapsto(\delta e,\delta C,2\delta w)$ in the 318 frame/form/SUSY coordinates | 176 |
| $E_0$ | Symmetric map $K_\psi\longmapsto\psi$ from (3.21), with both SUSY ghosts equal to $Q$ | 35 |

Explicitly, in the scaled units $C_0$ sends $\lambda$ to its infinitesimal frame rotation and to $\sum_{a<b}\lambda^{ab}\Gamma_{ab}Q$ in the $2w$ slot. It sends a vector-spinor to $B(Q,\Gamma^a\psi_\mu)$ and $-\sum_{\rm cyclic} B(Q,\Gamma_{\mu\nu}\psi_\rho)$ in the frame and three-form slots. In $E_0$ the rank-one and rank-two spinor bilinears vanish. The rank-five term survives. The additional Lorentz–gravitino and Lorentz–Lorentz source blocks vanish at this background by the reduced expressions (B.9), (C.10). The higher form-ghost terms (B.7), (C.4) add no zero-jet quadratic block. The code checks $N_0(C_0)_w=0$, $(C_0)_\psi E_0=0$ and $E_0=E_0^t$ over the integers. Dropping the open-algebra block would leave 70 spurious BV coordinates.

**The polarization.** Choose the following fibre Lagrangian $L$. The adjoints use the ordinary orthonormal component/exterior bases in the specified units. These choices are invariant as subspaces under compact $SU(5)$ and the diagonal rotation combined with ghost-number scaling that fixes $Q$. The pivot lists select generators for image spaces. Using only the names of the pivots as coordinate axes would give a different slice.

| Fibre variables | Actual directions integrated |
|---|---|
| Odd $X,Y$ | $X=\operatorname{im} C_0^t$ in $(\lambda,\psi)$, $Y=\operatorname{im} C_0$ as covectors in $(K_e,K_C,K_{2w})$. There are 176 of each. In the input quotient these consist of 55 independent Lorentz columns plus 121 gravitino columns. |
| Even $U,V$ | $U$ consists of the 16 spinors of degrees 3, 4 and 5 in the SUSY ghost. $V$ consists of the six covectors on $c^{b_i},c^t$ and the ten on $(c_2)_{z_i z_j}$, $i<j$. |
| Even $H$ | $H=\operatorname{im}E_0$ in the 352 gravitino source coordinates using the displayed component bases. There are 35 directions with nondegenerate symmetric fibre form. Their classical partners are their images under $d_0$. |

Here $d_0$ is the algebraic, zero-derivative part of the shifted differential. The two syzygies imply $L$ is isotropic, including $X_\psi^tH=0$ and $Y_w^tU=0$. The restrictions $M=Y^t C_0X,\ N=(N_0)_{V,U},\ T=H^t E_0H$ are invertible. Thus $F=L\oplus d_0L$ is a nondegenerate contractible BV subspace. Take the retained directions to be $F^{\perp_\omega}$. Its dimension is $1606-2(2\cdot176+2\cdot16+35)=768$. The one-form and scalar form-ghost towers and their duals have no independent zero-jet pivots. Their exterior derivatives and the shifted form-ghost equations remain in the spacetime complex. This is an elimination of one full algebraic fibre, before identifying the resulting interacting theory with RSW.

**Exact pair-by-pair specification.** cyclic-fibre.json gives the coordinates and integer coefficients of every actual $X,Y,U,V,H$ vector and the three nonsingular pairings. For identity cross-pairings replace $Y$ by $YM^{-t}$ and $V$ by $VN^{-t}$. The 35 even auxiliary directions are paired with $d_0H$ by the symmetric form $T$. flat-pivot-atlas.json provides a shorter map of the generating component names. Both are generated from the printed component action by cjs_aux.py, fibre_determinant.py and export_fibre.py.

**Relation to the published twists.** RSW eq. (9) and HPR eq. (2.3) give the four free potential bundles $(\beta,\gamma,\mu,\nu)$ of ranks $(1,5,5,1)$ over $\Omega^{0,\bullet}(\mathbb C^5)\otimes\Omega^\bullet(\mathbb R)$. Their total fibre dimension is $12\cdot64=768$. RSW immediately before and in eq. (23) identify metric components, holomorphic diffeomorphism ghosts, and the zero-/one-holomorphic-index pieces of the three-form. HPR eq. (2.4) instead describes field strengths, with a degenerate copairing. Its worked component staircase (2.5) is for the **maximal** twist. The underlying free pure-spinor computation is Saberi–Williams §5, eqs. (102)–(104), and §7.3, eq. (120). The rank agreement and the component tests below supply useful normalizations; they do not by themselves identify the full residual action with RSW. The π0 agent's stage-1 report uses the same potential convention, finds zero on four middle legs in the pure-spinor transfer and leaves the mixed scalar coefficient open. [RSW, arXiv:2111.03049](https://arxiv.org/pdf/2111.03049) · [HPR, arXiv:2506.02246](https://arxiv.org/pdf/2506.02246) · [Saberi–Williams, arXiv:2106.15639](https://arxiv.org/pdf/2106.15639)

## 2. Why this determinant can be computed without a spacetime propagator

**Proved for formal auxiliary integration with pointwise products.** In this *linear* polarization the bare action is affine in $V$. Its equations $F_V=0$ determine the 16 entries $u$ locally at fixed retained fields. Indeed $s c$ and $s c_2$ depend on the frame, three-form, ghosts and their derivatives, but involve no auxiliary $\psi,\lambda,K_\psi$ and no derivative of $u$. Write $N=\partial_uF_V$. Its nonzero flat determinant gives a unique formal solution $u_*$.

At $u_*$ the action is affine in $Y$. The corresponding equations $F_Y=0$ determine $X$. Frame and three-form supersymmetry variations are linear in $\psi$. Frame and spin-ghost rotations are linear in $\lambda$, and the last term in (3.19) is linear in $\psi$. Thus $M=\partial_X F_Y$ is a pointwise multiplication matrix. Differentiated $w$ can enter the forcing in $F_Y$, never this diagonal block. After substituting $X_*$ the only quadratic in the remaining fibre source $H$ is (4.16), with Hessian $T$ proportional to $H^tE(e,w_*)H$. All other terms are at most linear in $H$, including (4.20) with a retained Lorentz source. Completing this Gaussian finishes the integral. Locally this procedure needs algebraic inverses and derivatives of already determined fields, with no inverse spacetime derivative.

Consequently the normalized multiplicative factor is
\[
 \frac{J}{J_0}
 =\frac{\det M}{\det M_0}
  \frac{\det N_0^{\rm fib}}{\det N}
  \left(\frac{\det T_0}{\det T}\right)^{1/2}.
\]
The odd constraint contributes the numerator. The even constraint and the symmetric even Gaussian contribute the denominators. Here $N_0^{\rm fib}$ denotes the restricted square 16-by-16 matrix. This identity follows by formal Fourier/Gaussian integration in the order $V,u$ then $Y,X$ then $H$. It also applies on a finite pointwise discretization; derivative operators in the forcing or in the $XX$ block do not change these determinants. No claim that a discretization satisfies the continuum quantum master equation is needed for this calculation.

**Source dependence.** The matrices $N,M,T$ and the solution $u_*$ in this order are independent of the background antifields. Source-dependent terms do change the full Hessian. For instance the retained $K_\psi[b_2]$ of exterior mask 4, which obeys $E_0 K=0$ and $(C_0)_\psi K=0$, changes the mixed $U,H$ block through $E'(Q)[u]K$. One entry is 64,512 in the script's $55{,}296 E$ units. This mixed block drops out of the determinant. This statement concerns antifields; dependence on retained ghosts through $w_*$ and the classical equations is included. A direct comparison of the full 352-by-352 odd and 67-by-67 even Hessian determinants with their factorized expression passes modulo 1009 with this source and the nonzero Pauli block present.

## 3. First variation on the retained fields

At the constant flat background put $e=1+\delta e$, write $A$ for the ordinary three-form fluctuation, and label singlets in the order
\[
 (\delta e_{b_i}{}^{b_i},\ \delta e_{z_i}{}^{z_i},\
   \delta e_t{}^t,\ \delta C_{b_i z_i t},\ \delta w_0),\qquad i=1,\ldots,5 .
\]
Repeated diagonal entries in this tuple have the displayed value for **each** $i$. The intersection of these five singlets with the retained matter slice has basis $v_1=(1,1,5,1,0)$ and $v_2=(0,2,0,0,1)$. Both are orthogonal to the entire image of $C_0$ in the scaled coordinates and obey the linear ghost equations. They are genuine independent residual directions. Set $(x,y)$ to their amplitudes.

| Input | $\partial\log\det M$ | $-\partial\log\det N$ | $-\frac12\partial\log\det T$ | $\partial\log J$ |
|---|---:|---:|---:|---:|
| $v_1$ | $84295/258$ | $-10$ | $1325/6$ | **$23115/43$** |
| $v_2$ | $886451/1806$ | $-56$ | $80$ | **$929795/1806$** |
| One shear $\delta e_{b_1}{}^{z_1}$ | 0 | 0 | 0 | **0** |
| Transverse $\delta C_{b_1 b_2 z_3}$ with holomorphic momentum along $z_4$ | 0 | 0 | 0 | **0** |

For example, $E(e,aQ)=(\det e)^{-1}a^2(e\otimes1)E_0(e^t\otimes1)$ in the original frame coordinate basis. The other blocks use directly $v^\mu=e_a{}^\mu B(w,\Gamma^a w)$ and $\Omega_{\mu\nu}=e_\mu{}^a e_\nu{}^b B(w,\Gamma_{ab}w)$ including the $C_{\lambda\mu\nu}v^\lambda$ term in (3.16). The first implementation computes the three traces of the inverse flat matrix times its first variation over $\mathbb Q$. The independent implementation builds *undifferentiated* finite-background matrices from all rank-one, rank-two and rank-five terms of (3.21). Determinant ratios at a displacement $p$ modulo $p^2$ recover the two derivatives at primes $101,1009,1013$ with residues $(49,43),(913,445),(514,171)$. The denominators are units at these primes.

The shear changes 44 entries of the odd constraint block and one entry of the even open-algebra block. For the three-form wave the Pauli term in (2.1) changes six entries of the odd $XX$ block. With $F_{b_1 b_2 z_3 z_4}=+1$, one stripped entry is 384. The calculation checks the flux leaves zero linear forcing in the SUSY transformation (2.6) at $Q$ and the Lorentz-ghost equation (3.17); the holomorphic null momentum is transverse. A nonzero Hessian entry and a zero determinant derivative thus occur on the *same* physical wave.

For comparison with the free names, project the physical frame response to a unit holomorphic diffeomorphism divergence, $\delta e=-\partial c$, onto these singlets. Its amplitudes are $(-1/215,-7/86)$, with $\partial\log J=-985271/22188$ on that projection. Projecting the diagonal physical three-form $\sum_i C_{b_i z_i t}$ with unit coefficient on each component gives $(6/43,-5/86)$, with $\partial\log J=7000985/155316$. The scalar Gram matrix is $\left(\begin{smallmatrix}40&10\\10&24\end{smallmatrix}\right)$. The first projection is the free divergence direction; the second comes from the trace slot of the potential. Full nonlinear RSW field units can mix representatives. The linear term is a bosonic one-leg, zero-derivative term at one-loop order after fixing $Q$.

## 4. The nine-form/one-vector question

**Direct restriction, proved on the holomorphic component slice.** Represent the holomorphic vector by $c^z$ and take the potential one-form in the holomorphic $c_{1,z}$ directions of the reducible $C$ tower. The latter identification can also be read off directly: $d c_0$ shifts these components by an exact holomorphic one-form, and their derivatives in $s c_{2,zz}$ produce the closed two-form $W$. Use units in which the selected $V$ equations are $\beta_{zz}(w,w)=W$, absorbing the constant form-ghost normalization in $W$. On this slice they set
\[
 w_*=Q+\eta_3,\qquad \beta_{zz}(Q,\eta_3)=W/2.
\]
Exterior degree removes the degree-four and degree-five corrections in these equations. The map from the ten degree-three spinors to the ten holomorphic two-form components is nonsingular. $\beta^{z}(w_*,w_*)$ can be nonzero for a nondecomposable $W$, as it should be for the odd/odd bracket. The holomorphic diffeomorphism mode affects the forcing, not the determinant blocks, on this slice.

Under the rotation assigning $-1,+1,0$ to $b,z,t$ and $k-5/2$ to a degree-$k$ spinor, compensate by $5/2$ times the physical ghost number. It fixes $Q$. The fluctuation $\eta_3$ has charge $+3$ and the metric shear $b\to z$ has charge $+2$. The fibre subspaces are invariant under this circle, so each normalized determinant is an invariant formal function, regular at the origin. A term of positive degree in only these positive-charge directions cannot occur. With a coordinate three-form carrying at most one holomorphic index, the explicit $C_{\lambda z_i z_j}$ term also vanishes in $N$. Thus the bare Jacobian has **no direct vertex with nine of these forms and one of these vectors**, even though its matrices can change. This is a restriction of a one-loop measure functional; it is not an evaluation of B's odd two-loop Ward vector.

**Exact mixed check.** holomorphic_modes.py supplies nine labelled $k_i\wedge a_i$ and a tenth conserving, transverse vector. Two finite choices of the nine form amplitudes give determinant ratios $(1,1,1)$ over $\mathbb Q$ for the three blocks. The second case includes a finite metric shear and a transverse ordinary three-form. It changes 616 entries of $M$ and four of $T$; the residual vector from the spinor square is $(-4,-8,-12,-4,8)$. Thus this is a check on nontrivial forms and matrices. No large graph sum is involved.

**Reach at the physical weight.** On a flat fixed-density product prescription the determinant above is a multiplication operator. Its isolated functional trace is a power contact: with a scalar Euclidean heat trace it is $(4\pi\epsilon)^{-11/2}\int d^{11}x\,\log(J/J_0)$. There is no finite or logarithmic contribution in this isolated trace after subtraction of the power, and a scaleless dimensional integral gives zero. The computed scalar tadpole has zero holomorphic derivatives; B's ten-leg anomaly sector has 27. There is no contribution from this determinant alone to the finite weight-eighteen anomaly in the specified flat, mass-independent subtraction. This conclusion does **not** identify the subtraction with the matched holomorphic-gauge scheme.

There is a second derivative count in these component coordinates. Each differentiated forcing in the 16 equations for $u_*$ has at most one derivative and contains at least one retained field. The determinant matrices contain no derivatives of $u_*$. Formal implicit substitution therefore yields at most $n$ spacetime derivatives in a degree-$n$ Taylor coefficient of the bare Jacobian. At six legs this gives at most six. B’s natural one-loop ambiguity sectors require $11+a/2$ holomorphic derivatives at even form count $a$ (RESPONSE-004 §1.1). Identifying the component and RSW coordinates without additional derivative insertions would exclude this bare power contact from those finite six-leg terms as well.

In a regulator which treats algebraic and retained lines together, contact terms, lower counterterms, transverse source derivatives and retained loops must still be matched. A functional whose direct restriction vanishes can enter a bracket through transverse derivatives. The scalar direction is particularly relevant because the RSW BF interaction depends on $\nu$. A conclusion about such contributions requires comparing the full one-loop functional, its regulator and measure, and the residual classical cyclic map. The result removes the assumption that every auxiliary integration individually has constant determinant. It gives an explicit local factor to compare or subtract, with a zero direct restriction in the requested sector. Physical π0, π3 and the cancellation equation remain open.

## 5. Controls and reproducibility

Run the scripts in this folder with the project's Python, NumPy and python-flint, single-threaded. cjs_aux.py builds the algebraic maps; export_fibre.py writes the explicit fibre directions and pairings. fibre_determinant.py computes the rational first variations. check_finite.py independently checks finite determinants, the open tensor, the residual source and flux. holomorphic_modes.py evaluates the two nine-input configurations; check_full.py compares the full signed Hessians; scalar_directions.py gives the two scalar calibrations. The JSON outputs record inputs, signs, basis order and numerical results.

Through the shared trace routine the finite toy gives $-a'/2a=-1/2$ at the specified point, and the 10D algebraic doublet gives zero. In the full determinant routine a nonzero off-diagonal source block leaves the reference determinant unchanged; the variable even Hessians $a=1,3,7$ give squared normalized ratios $1,673,865$ modulo 1009, exactly $1/a$. The role of the constant 10D doublet and the actual 10D Berezin/source control are documented in the parent π3 report and sym-doublet.json. Every run here was single-core and completed in seconds.
