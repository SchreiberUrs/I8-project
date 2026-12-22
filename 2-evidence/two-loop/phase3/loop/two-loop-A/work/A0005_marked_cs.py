"""An actual evanescent CJS master-defect vertex in the integrated CS/form sector.

The tester is the first derivative of an external diffeomorphism ghost. It is
contracted with the momentum-complement projector k. All four metric waves
are barred. This is a regulated source tester, separate from a physical read.
"""
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from itertools import combinations
import json


def fixed_density_ward(axes, derivative, dimension):
    # tau = tr L, minus one L action on each of the eleven coordinate slots.
    # Compute on a basis exterior form and a diagonal generator. The physical
    # density selects the barred unit 11-form. Diagonal L cannot change a blade.
    physical = tuple(range(11))
    if axes != physical:
        return 0
    return sum(derivative) - sum(derivative[j] for j in axes)


def main():
    root = Path(__file__).resolve().parent
    checks = []
    for k, t in ((0, 0), (1, 0), (2, 1), (3, 0)):
        n = 11 + k + t
        barred = [1] * 11 + [0] * (k + t)
        affine = [0] * 11 + [1] * k + [0] * t
        blades = list(combinations(range(n), 11))
        for axes in blades:
            assert fixed_density_ward(axes, barred, n) == 0
            assert fixed_density_ward(axes, affine, n) == k * int(axes == tuple(range(11)))
        checks.append([k, t, len(blades)])
    direct = json.loads((root / 'A0005-form-theta.json').read_text(encoding='utf-8-sig'))
    same = Fraction(direct['same_edge_over_pi'])
    different = Fraction(direct['different_edges_over_pi'])
    unmarked = -Fraction(1, 12) * (6 * same + 6 * different)
    assert unmarked == Fraction(7, 598908744720)
    # tr k = -2 epsilon; two separate positions for the insertion in the theta.
    marked = -2 * 2 * unmarked
    assert marked == -Fraction(7, 149727186180)
    print(json.dumps(dict(script_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
                          integer_lifts=checks, marked_CS_endpoints=2,
                          unmarked_residue_over_pi=str(unmarked),
                          finite_K_trace_tester_over_pi=str(marked)),indent=2))


if __name__ == '__main__':
    main()
