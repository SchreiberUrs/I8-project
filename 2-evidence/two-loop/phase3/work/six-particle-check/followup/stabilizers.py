"""Little-group test in the real spin eight, independent of branching tables."""
from normal_forms import (C,J,combo,linear_action,mkset,proj_cols,rref,sign,skew,star)


def cayley_action(two):
    return {b: x for b in mkset(8,2)
            if (x := sum(v*C.get(a|b,0)*sign(a,b) for a,v in two.items() if not a&b))}


def stabilizer_check():
    planes = [{i:1} for i in mkset(8,2)]
    # The +3 eigenspace of contraction with Phi carries the vector seven.
    second = combo([(1,planes[1]),(1,cayley_action(planes[1]))])
    assert second and second != J
    assert cayley_action(J) == combo([(3,J)])
    assert cayley_action(second) == combo([(3,second)])
    assert set(J).isdisjoint(second)
    # Gauge algebra fixing the Cayley form in the spin representation.
    spin_gens = [combo(zip(coeff,planes)) for coeff in rref(
        proj_cols([linear_action(C,skew(p)) for p in planes]),len(planes))]
    assert len(spin_gens) == 21
    # In two-spinor degree two the -1 space is the 21.
    two_basis = spin_gens
    assert all(cayley_action(p) == combo([(-1,p)]) for p in two_basis)
    # In degree four the anti-self-dual subspace is the 35.
    four_basis = [combo([(1,{i:1}),(-1,star({i:1},8))]) for i in mkset(8,4) if i < (255^i)]
    assert len(four_basis) == 35
    receipt = []
    for normals in ((J,), (J,second)):
        constraints = [row for v in normals for row in proj_cols(
            [linear_action(v,skew(p)) for p in spin_gens])]
        stabilizer = [combo(zip(coeff,spin_gens)) for coeff in rref(constraints,len(spin_gens))]
        def fixed_dimension(basis):
            rows = (row for generator in stabilizer for row in proj_cols(
                [linear_action(f,skew(generator)) for f in basis]))
            return len(rref(rows,len(basis)))
        receipt.append([len(stabilizer),fixed_dimension(two_basis),fixed_dimension(four_basis)])
    return receipt
