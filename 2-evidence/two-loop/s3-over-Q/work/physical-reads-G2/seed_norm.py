"""FOLLOWUP-001 (i): arithmetic links between the quintic normalizations (G2)."""
from fractions import Fraction as F
smu, sg, v = F(-1, 4), F(-1, 8), F(-1, 64)
# pi0 chain, per beta*kappa
K5, W, G, U = F(-1, 4), F(1, 2), F(-1, 8), F(1, 8); w = 1/W
cl_pi0 = w*K5**3*U**4/G**5            # classical multiplier per (beta kappa)^3
# Gate A2 chain in four-creator units: G = U = g0 = -1/8, k = kappa/4, xi = w = 2
g0, k, xi = F(-1, 8), F(1, 4), F(2)
cl_A2 = xi*k**3*g0**4/g0**5
print('classical multiplier per (beta kappa)^3: pi0', cl_pi0, ' GateA2', cl_A2, ' ratio', cl_pi0/cl_A2)
print('in alpha^3 (beta kappa = 2 alpha): pi0', cl_pi0*8, ' GateA2 mu =', cl_A2*8)
# stripped detector value of the unit seed on the unit-graviton / unit-C test (stage-7 packet)
# physical read on unit gravitons = K_read*seed0*(-1/2)^4 ; K5 = K_read smu^4 sg / v
Kread, seed0 = F(-8), F(1)
phys_unit = Kread*seed0*F(-1, 2)**4
D_seed = phys_unit/(Kread*smu**4*sg/v)
print('physical action read on unit gravitons + C5:', phys_unit, ' (Gate A2 §6: -kappa/2)  stripped seed detector D =', D_seed, ' (Gate A2 D(U1) = -2)')
# GPW: coefficient of C^(TrR^4 - 1/4 (TrR^2)^2) per unit t8t8R^4 coefficient
print('GPW raw characteristic coefficient per a:', F(-3**2*2**13, 192))
