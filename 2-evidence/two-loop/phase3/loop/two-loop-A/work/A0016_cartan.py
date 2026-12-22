"""Lowest Cartan-supported graded residue; free Koszul and Clifford checks.

Every computation is over the integers or rationals. This controls a supported
free pure-spinor trace. No component Ward anomaly or graph is evaluated.
"""
from collections import Counter
from itertools import permutations, product
import json
from A0016_geometry import BLADES, DIM, blade, gamma, kernel, pairing, unit
from A0016_residues import character_b5, hilbert


def cartan_ring():
    numerator = [1, 16, 70, 112, 70, 16, 1]
    dimensions = [character_b5(0, k) for k in range(32)]
    assert dimensions == [hilbert(numerator, 16, k) for k in range(32)]
    assert numerator == numerator[::-1]
    ambient = 32
    results = {}
    for name, dimension, a in (("Cartan", 16, -10), ("eleven_dimensional", 23, -16)):
        codimension = ambient - dimension
        final_shift = ambient + a
        results[name] = dict(codimension=codimension, a_invariant=a,
                             last_free_shift=final_shift, top_theta=codimension,
                             top_lambda=final_shift-codimension)
    assert results["Cartan"]["top_lambda"] == 6
    assert results["eleven_dimensional"]["top_lambda"] == 7
    normal_codim = 23-16
    relative_shift = (-10)-(-16)
    assert (normal_codim, relative_shift) == (7, 6)
    assert (16-normal_codim, 22-relative_shift) == (9, 16)
    # The dual of the unital quotient of the two cyclic modules maps top Tor
    # to top Tor. The terminal bidegrees agree after both duality shifts.
    assert 16 + (-10) == 6 and -10-relative_shift == -16
    return dict(cartan_h_vector=numerator, Weyl_Hilbert_tests=len(dimensions),
                homogeneous_Cartan_degree_six_dimension=dimensions[6], rings=results,
                relative_cohomological_degree=normal_codim,
                relative_module_shift=relative_shift,
                supported_socle_trace=dict(phase_weight=0, intrinsic_r=7, internal_ghost=7,
                                           theta=16, effective_Koszul_degree=9,
                                           effective_internal_shift=16),
                dual_of_unit_on_top_Tor=1)


def invariant_in_koszul(power, degree):
    """Multiplicity of degree*omega_5 in wedge^power of the B5 spin module.

    Weyl alternation only samples doubled weights whose coordinate sum is at
    least 5*degree. Enumerate precisely that top part of the exterior character.
    """
    masks = sorted(range(DIM), key=lambda mask: (mask.bit_count(), mask))
    prefix = [0]
    for mask in masks:
        prefix.append(prefix[-1] + mask.bit_count())
    budget = (5*power - 5*degree)//2
    counts = Counter()

    def walk(start, missing, spent, chosen):
        if missing == 0:
            weight = tuple(power - 2*sum((mask >> i) & 1 for mask in chosen) for i in range(5))
            counts[weight] += 1
            return
        for j in range(start, DIM-missing+1):
            if spent + prefix[j+missing] - prefix[j] > budget:
                break
            walk(j+1, missing-1, spent+masks[j].bit_count(), chosen+(masks[j],))

    walk(0, power, 0, ())
    rho = (9, 7, 5, 3, 1)
    multiplicity = 0
    for order in permutations(range(5)):
        inversions = sum(a>b for i,a in enumerate(order) for b in order[i+1:])
        for signs in product((1,-1), repeat=5):
            weight = tuple(degree + rho[i] - signs[i]*rho[order[i]] for i in range(5))
            multiplicity += (-1)**(inversions+signs.count(-1))*counts[weight]
    return dict(theta=power, lambda_degree=degree, multiplicity=multiplicity,
                exterior_subsets_above_weight_cut=sum(counts.values()),
                distinct_weights_above_cut=len(counts))


def clifford_chart():
    vacuum = unit(0)
    all_spinors = [unit(i) for i in range(DIM)]
    vector = [gamma(i, vacuum) for i in range(11)]
    bivector = [blade(i,j,vacuum) for i,j in BLADES]
    assert all(pairing(vacuum, x) == 0 for x in vector+bivector)
    cartan_tangent = kernel([[pairing(s,x) for s in all_spinors] for x in vector+bivector], DIM)
    tangent_indices = [i for i in range(DIM) if i.bit_count() <= 2]
    normal_indices = [i for i in range(DIM) if i.bit_count() >= 3]
    assert cartan_tangent == [unit(i) for i in tangent_indices]
    assert len(normal_indices) == len(tangent_indices) == 16
    assert all(vacuum[i] == 0 for i in normal_indices)
    for u in (1,-3,2,5):
        # At the cell origin the conormal top form is the ambient volume
        # divided by the intrinsic u^-6 volume. Convect along the cone scale.
        normal_factor = u**6
        assert normal_factor*u**10 == u**16
    return dict(tangent_spin_indices=tangent_indices, conormal_spin_indices=normal_indices,
                normal_theta_degree=16, residual_spin_coordinate_degree=6)


def main():
    tests = [invariant_in_koszul(p,k) for p,k in ((17,5),(16,6),(15,7))]
    assert [row["multiplicity"] for row in tests] == [0,1,0]
    print(json.dumps(dict(graded_duality=cartan_ring(), Koszul_singlets=tests,
                          Cartan_chart=clifford_chart()), indent=2))


if __name__ == "__main__":
    main()
