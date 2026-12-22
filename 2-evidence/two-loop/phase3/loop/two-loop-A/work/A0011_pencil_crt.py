"""Join all pair residues on an actual conserved two-parameter slice over Q[X,Y].
Newton interpolation is over the polynomial coefficient ring; each exact division
certifies simultaneous compatibility, including every multiple intersection."""
from A0011_soft_pencil import *
def at(coeffs,y):
    z=Poly([])
    for c in reversed(coeffs):z=z*y+c
    return z
def affine(A,B,C,c,d):
    # On a divisor use X as parameter and Y=c+dX.
    return line(A+B*c,B*d+C)
def show(p):return [str(q) for q in p.coeffs()]
def reconstruct(seed):
    base,dx,dy,ds=pencil(seed)
    def mass(P,i,j):return det4(P[:,[2*i,2*i+1,2*j,2*j+1]])
    ms={}
    for i,j in ED:
        c=mass(base,i,j);a=mass(base+dx,i,j)-c;b=mass(base+dy,i,j)-c
        assert mass(base+2*dx-3*dy,i,j)==c+2*a-3*b
        ms[i,j]=c,a,b
    shear=next(k for k in range(20) if all(k*a+b for c,a,b in ms.values() if a or b))
    # x=X+shear*Y, y=Y. Resulting line Y=c_e+d_e X.
    slopes={e:(-c/(shear*a+b),-a/(shear*a+b)) for e,(c,a,b) in ms.items() if a or b}
    assert len(set(slopes.values()))==len(slopes)
    basis=[Poly([1])];nums=[[],[]];values={};cert=[]
    for e,(c,d) in slopes.items():
        Y=Poly([fq(c),fq(d)]);P=affine(base,shear*dx+dy,dx,c,d)
        rr=[affine(r,shear*rx+ry,rx,c,d) for r,rx,ry in ds]
        goals,den=boundary(P,rr,e)
        assert den
        values[e]=(Y,goals);norm=at(basis,Y);assert norm
        for out,goal in zip(nums,goals):
            delta=goal-at(out,Y);q,rem=divmod(delta,norm)
            if rem:raise ArithmeticError((seed,e,norm.factor(),rem.degree(),str(rem[0])))
            out.extend([Poly([])]*(len(basis)-len(out)))
            for j,h in enumerate(basis):out[j]+=q*h
        basis=[a-b*Y for a,b in zip([Poly([])]+basis,basis+[Poly([])])]
        assert not at(basis,Y)
        cert.append(dict(edge=e,intersection_multiplicity=norm.degree(),boundary_degrees=[v.degree() for v in goals]))
    for e,(Y,goals) in values.items():assert [at(out,Y) for out in nums]==goals
    deg=[max(i+z.degree() for i,z in enumerate(out) if z) for out in nums]
    return dict(seed=seed,shear=shear,masses={str(e):list(map(str,q)) for e,q in ms.items()},joined=cert,
            total_degree=deg,numerators_by_Y_and_then_X=[[show(z) for z in out] for out in nums])
def main():
    controls();return dict(slices=[reconstruct(k) for k in (132,137)],
        convention='D is the product of all fifteen physical pair masses on each slice; fixed four independent flavour testers, no other poles. The representative has Y degree less than the number of nonconstant lines.',
        scope='Each chart is a separate polynomial interpolation with a fixed remainder convention. Global compatibility of the regular part across charts has not been imposed.',
        sha256={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),W/'A0011_soft_pencil.py',W/'A0011_pair_dual.py')})
if __name__=='__main__':print(json.dumps(main(),indent=1))

