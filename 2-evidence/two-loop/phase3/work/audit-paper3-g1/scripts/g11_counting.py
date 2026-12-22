"""G1.1: exact checks of the hbar counting and the order-t^6 Slavnov bookkeeping (paper 3 sec 3).
Pure bookkeeping; no physics input beyond the stated gradings."""
import json, itertools
from fractions import Fraction as F
res={}
# t = hbar^(1/3); beta = b (hbar kappa^2)^(2/3) -> t^2 ; each light loop -> t^3
sols=[(L,j) for L in range(0,7) for j in range(0,7) if 3*L+2*j==6]
res['solutions_3L+2j=6']=sols; assert sols==[(0,3),(2,0)]
# derivative weight r = 9L + 6j must equal 18 on the same solutions
res['weight_check']=all(9*L+6*j==18 for L,j in sols)
# one loop at weight 18 would need insertion weight 9 = 6j -> j=3/2 (not an integer insertion order)
res['one_loop_needs_j']=str(F(18-9,6))
# grades present in the 1PI expansion through t^6: tree j -> 2j ; one loop -> 3+2j ; two loop -> 6+2j
grades={('tree',j):2*j for j in range(4)}
grades.update({('1loop',j):3+2*j for j in range(2)}); grades[('2loop',0)]=6
pairs=sorted({tuple(sorted([a,b])) for a,b in itertools.product(grades,repeat=2) if grades[a]+grades[b]==6})
res['bracket_pairs_at_t6']=[[str(p[0]),str(p[1])] for p in pairs]
# expected: (tree0,2loop0) -> s Gamma_2 ; (tree0,tree3) -> s S_3 ; (tree1,tree2) -> (S1,S2)=O ; (1loop0,1loop0) -> (G1,G1)
exp={(('1loop',0),('1loop',0)),(('2loop',0),('tree',0)),(('tree',0),('tree',3)),(('tree',1),('tree',2))}
res['bracket_pairs_as_expected']= set(pairs)==exp
# one-loop UV gamma factor Gamma(a-j-D/2) at D=11: argument half-integral for all integers a,j -> never a pole
res['one_loop_gamma_args_half_integral']=all(((2*a-2*j-11)%2)==1 for a in range(-20,21) for j in range(0,21))
# Stage-1 table: one loop with N insertions has relative hbar order 1+2N/3
res['one_loop_orders']={N:str(1+F(2*N,3)) for N in range(3)}
# A1 weights: R^4 insertion 6; one loop + one insertion 15; one loop + two insertions 21
res['A1_weights']=[9+6,9+12]

# A4 example: massless one-loop bubble with measure d^dk/pi^(d/2) at d=11:
# Gamma(2-d/2)Gamma(d/2-1)^2/Gamma(d-2) (p^2)^(d/2-2) = pi^(3/2)/6144 (p^2)^(7/2)
import math
def g_half(x2):  # Gamma(x2/2)/sqrt(pi) for odd x2
    if x2>0:
        m=(x2-1)//2; return F(math.factorial(2*m),4**m*math.factorial(m))
    m=(1-x2)//2; return F((-4)**m*math.factorial(m),math.factorial(2*m))
bub=g_half(4-11)*g_half(11-2)**2/math.factorial(11-3)   # times pi^(3/2)
res['bubble_d11_coeff_of_pi^(3/2)']=str(bub); assert bub==F(1,6144)
# (p^2)^(9/2) squared is (p^2)^9: a local degree-18 kernel from two nonlocal degree-9 kernels
print(json.dumps(res,indent=1)); json.dump(res,open('out/g11_counting.json','w'),indent=1)
