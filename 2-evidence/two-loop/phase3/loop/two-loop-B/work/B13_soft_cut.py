"""Exact finite-radius two-particle cut with one physical D^4 R^4 insertion in the soft band."""
from fractions import Fraction as F
from math import factorial, prod

RHO = F(35,32)  # x-coordinate density on S^8 is RHO*(1-x^2)^3


def density(x, c, *, fourier=False):
    """Return the normalized x density of the two Einstein/contact placements."""
    x, c = F(x), F(c)
    assert abs(x)<=1 and abs(c)<1
    b2 = (1-c*c)*(1-x*x)
    aligned = (1-x*x)**2*(3+c*c*x*x+b2/8)
    tilted = F(0)
    for sign in (-1,1):
        a = 1+sign*c*x
        root = abs(x+sign*c)
        if fourier:
            if root:
                r2 = b2/(a+root)**2
                value = (10-15*r2+6*r2**2-r2**3)/(10*root)
            else:
                value = F(6,5)/a
            tilted += (1-x*x)**3*value/2
        else:
            num = -root**5 + a*(root**4-root**2*b2/2+3*b2*b2/8)
            tilted += F(8,5)*num/(1-c*c)**3
    return RHO*(aligned+(3+x*x)*tilted)


def mul(p,q):
    result = [F(0)]*(len(p)+len(q)-1)
    for i,a in enumerate(p):
        for j,b in enumerate(q):
            result[i+j] += a*b
    return result


def poly_at(p,x,order=0):
    return sum(p[k]*F(factorial(k),factorial(k-order))*x**(k-order) for k in range(order,len(p)))


def interval_poly(a,b,c):
    nodes = [a+(b-a)*j/7 for j in range(8)]
    poly = [F(0)]*8
    for i,x in enumerate(nodes):
        basis = [F(1)]
        for j,y in enumerate(nodes):
            if j!=i:
                basis = mul(basis,[-y/(x-y),1/(x-y)])
        for k,coef in enumerate(basis):
            poly[k] += density(x,c)*coef
    for j in range(14):
        x = a+(b-a)*j/13
        assert poly_at(poly,x)==density(x,c,fourier=True)
    return poly


def one_angle(K,c):
    c = F(c)
    assert (K*c).denominator==1 and 0<c<1
    points = [F(-1),-c,c,F(1)]
    jumps = {k:F(0) for k in (1,3,5,7)}
    continuum = F(0)
    for a,b in zip(points,points[1:]):
        poly = interval_poly(a,b,c)
        continuum += sum(v*(b**(i+1)-a**(i+1))/(i+1) for i,v in enumerate(poly))
        for k in jumps:
            jumps[k] += poly_at(poly,b,k)-poly_at(poly,a,k)
    assert continuum == (87+c*c)/12
    assert density(-1,c)==density(1,c)==0
    bernoulli = (F(1,6),F(-1,30),F(1,42),F(-1,30))
    corrections = {2*i: B*jumps[2*i-1]/(factorial(2*i)*K**(2*i)) for i,B in enumerate(bernoulli,1)}
    assert corrections[2]==corrections[8]==0
    r = c*c
    A4 = F(7,384)*(21-2*r+13*r*r)/(1-r)
    A6 = F(-1,768)*(213-348*r+230*r*r-140*r**3+45*r**4)/(1-r)**3
    assert corrections[4]*K**4 == A4 and corrections[6]*K**6 == A6
    samples = {}
    for N in (1,2,3,4,5,8,13,21,32):
        values = []
        for j in range(-K*N,K*N+1):
            x = F(j,K*N)
            val = density(x,c)
            assert val==density(x,c,fourier=True)
            values.append(val)
        observed = sum(values)/(K*N)
        assert observed == continuum+sum(coef/N**degree for degree,coef in corrections.items())
        samples[str(N)] = str(observed)
    return {"K":K,"c":str(c),"H_infinity":str(continuum),
            "H_N_corrections_in_1_over_N":{str(k):str(v) for k,v in corrections.items() if v},
            "finite_radius_direct_sums":samples}


def certificate():
    angles = [one_angle(5,F(3,5)),one_angle(13,F(5,13)),one_angle(4,F(1,2))]
    # Convention: state tensor sews to s^4 K_4; identical two-particle phase volume Phi_2/2.
    # Phi_2/s^3 in units of pi^-4 computed independently from vol(S^8)=32*pi^4/105.
    phase = F(32,105)/(8*2**6*2**8)
    assert phase == F(1,430080)
    # Aligned limiting geometry must be evaluated on its own after the breakpoints merge.
    for steps in (1,2,3,5,16,31):
        aligned = sum(2*RHO*(1-F(j,steps)**2)**2*(3+F(j,steps)**2) for j in range(-steps,steps+1))/steps
        assert aligned == F(22,3)-F(7,8*steps**4)+F(5,48*steps**6)
    s = 100
    H = F(angles[0]["H_infinity"])
    # Both derivative assignments give 2/s times H. Include s^4 from the full state sum.
    cut = phase/2 * s**3 * s**4 * F(2,s) * H
    c = F(3,5)
    assert cut == F(s**6,5160960)*(87+c*c)
    angle_polynomial = s**6*(87+c*c)
    cyclic = sum(87*x**6 + x**4*(y-z)**2 for x,y,z in ((100,-80,-20),(-80,-20,100),(-20,100,-80)))
    return {"charge_towers":angles,"central_fixture": {"s":s,"two_particle_phase_in_pi_to_minus4_per_s3":str(phase),
        "s_channel_shape":str(angle_polynomial),"cyclic_shape":str(cyclic),
        "sewn_cut_in_K4_gE_gU_pi_to_minus4":str(cut),
        "measure":"half the Lorentz-invariant two-body phase space; real positive sewing, before Disc sign/i"}}
