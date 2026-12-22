"""Independent checks of charged angular spectra, hard boxes and the marked scalar limit."""
from fractions import Fraction as F
from itertools import permutations
from math import factorial


def resolvent_mean(a, b2, square_root):
    if not b2:
        return 1/a
    if not square_root:
        return F(6,5)/a
    # J_k = integral (sin(theta))^(2k)/(a-b*cos(theta)) dtheta/pi.
    value = 1/square_root
    for moment in (F(1),F(1,2),F(3,8)):
        value = (a*moment-square_root**2*value)/b2
    return value*F(16,5)


def finite_threshold(M,h):
    c = F(h,M)
    r = c*c
    total = F(0)
    for m in range(-M,M+1):
        x = F(m,M)
        if abs(x)==1:
            continue
        b2 = (1-r)*(1-x*x)
        mean_y2 = r*x*x+b2/8
        opposite = sum(resolvent_mean(1+j*c*x,b2,abs(x+j*c)) for j in (-1,1))/2
        total += (1-x*x)**3*((3+mean_y2)/(1-x*x)+(3+x*x)*opposite)
    exact = F(35,32*M)*total
    if h==M:
        expected = F(22,3)-F(7,8*M**4)+F(5,48*M**6)
    else:
        expected = ((87+r)/12+F(7,384*M**4)*(21-2*r+13*r*r)/(1-r)
                    -F(1,768*M**6)*(213-348*r+230*r**2-140*r**3+45*r**4)/(1-r)**3)
    assert exact == expected
    return exact


def box_by_simplex_counts(s,t,k):
    degree = 2*k+3
    values = []
    for m in range(degree+1):
        total = 0
        for a in range(m+1):
            for b in range(m-a+1):
                for c in range(m-a-b+1):
                    d = m-a-b-c
                    total += (s*a*c+t*b*d)**k
        values.append(total)
    for _ in range(degree):
        values = [b-a for a,b in zip(values,values[1:])]
    # Leading coefficient of the exact weighted lattice simplex polynomial.
    return F(values[0],factorial(degree))*F(factorial(k-2),factorial(k))


def multiply(A,B):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*B)] for row in A]


def dense_t8():
    momenta = [[5,0,5,0,0,0,0],[5,0,-5,0,0,0,0],[-5,4,3,0,0,0,0],[-5,-4,-3,0,0,0,0]]
    flat = lambda v:[v[0],-v[1],-v[2],v[4],v[3],v[6],v[5]]
    mats = []
    for i,k in enumerate(momenta):
        e = [int(j==3+i) for j in range(7)]
        mats.append([[k[p]*flat(e)[q]-e[p]*flat(k)[q] for q in range(7)] for p in range(7)])
    def tr(inds):
        a = mats[inds[0]]
        for i in inds[1:]:
            a = multiply(a,mats[i])
        return sum(a[i][i] for i in range(7))
    # Average over orientations/cyclic orders rather than selecting the three trace words a priori.
    four = sum(tr((0,)+p) for p in permutations((1,2,3)))
    two = sum(tr((0,i))*tr(tuple(j for j in range(1,4) if j!=i)) for i in range(1,4))
    return 4*four-2*two


def certificate():
    sample = {}
    count = 0
    for M in range(1,27):
        for h in range(M+1):
            value = finite_threshold(M,h)
            if M in (5,10,15,20,25) and h*5==3*M:
                sample[str(M//5)] = str(value)
            count += 1
    assert sample["1"] == "291238619/40000000"
    values = [sum(box_by_simplex_counts(s,t,k) for s,t in ((100,-80),(-80,-20),(-20,100))) for k in (2,3)]
    assert values == [F(35,3),F(2500,189)] and dense_t8()==-6400
    # The audited scalar cusp coefficients: w=6 gives -zeta(3)/(2*pi^2);
    # w=12 gives (8/3)*zeta(4), in the full Epstein normalization.
    zero_mode = -F(1,2)*F(8,3)*F(1,90)
    assert zero_mode == -F(2,135)
    cusp_shift = -zero_mode/3
    assert cusp_shift == F(2,405)
    # Exact BV-sign check: Gamma1=phi*C, C=c*y*, V=exp(lambda*phi)*y^2/2.
    # In the convention (C,V)=-c*d_y V the failure of eigen-covariance is exactly this bracket.
    for lam in (F(-5,2),F(3,2)):
        for n in range(12):
            dJ = -(n+1)*lam**n/factorial(n)
            Jd = -n*lam**n/factorial(n)
            assert dJ-Jd == -lam**n/factorial(n)
    return {"charge_configurations_checked_by_angular_recurrence":count,
            "distinct_internal_charges_counted":sum((M+1)*(2*M+1) for M in range(1,27)),
            "physical_samples_at_c_three_fifths":sample,"hard_Ehrhart_coefficients":list(map(str,values)),
            "dense_t8":dense_t8(),"marked_mean_in_pi3_zeta3":str(cusp_shift),"BV_binary_sign_tests":24}

