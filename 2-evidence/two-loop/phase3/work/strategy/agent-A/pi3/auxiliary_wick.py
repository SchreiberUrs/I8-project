"""Check the first QME defect under algebraic BV pushforward, by exact Wick moments.

One real even integration variable y on y*=0. h is the loop parameter.
Use a>0 at each test point. The coefficient computation is formal in h.
"""
from fractions import Fraction as F
from math import factorial
from pathlib import Path
from time import process_time
import json


def odd_moment(k):
    """(2k-1)!!, including the constant Gaussian moment."""
    result = 1
    for j in range(1, 2 * k, 2):
        result *= j
    return result


def check(a, da, g, dg, df, max_order=4):
    # Z = a^(-1/2) times sum z_j h^j, by the quartic expansion.
    z = [(-g / 24)**j * odd_moment(2*j) / (factorial(j) * a**(2*j))
         for j in range(max_order + 1)]
    dz = []
    for j, term in enumerate(z):
        d_numerator = F(0) if j == 0 else j * (-g / 24)**(j-1) * (-dg / 24)
        dz.append(d_numerator * odd_moment(2*j) / (factorial(j) * a**(2*j))
                  - term * 2*j * da/a)
    # Solve S0_x + v S0_y = 0 as v = y sum r_j y^(2j).
    r = []
    for j in range(max_order + 1):
        numerator = -da / 2 if j == 0 else (-dg / 24 if j == 1 else F(0))
        r.append((numerator - (g*r[-1]/6 if r else F(0))) / a)
        assert a*r[j] + (g*r[j-1]/6 if j else 0) == numerator
    # Two independent calculations of h^-2 times the marked defect.
    # (1) Integrate the parent insertion c*(df + div V), normalized by Z.
    # (2) Compute df + d_x log Z from the residual effective action.
    by_insertion, by_residual = [], []
    for j in range(max_order + 1):
        num = sum((2*m+1)*r[m] * (-g/24)**(j-m) *
                  odd_moment(m+2*(j-m)) /
                  (factorial(j-m) * a**(m+2*(j-m))) for m in range(j+1))
        insert = num - sum(z[n]*by_insertion[j-n] for n in range(1,j+1))
        residual = dz[j] - sum(z[n]*by_residual[j-n] for n in range(1,j+1))
        by_insertion.append(insert)
        by_residual.append(residual)
    by_insertion[0] += df
    by_residual[0] += df - da/(2*a)
    assert by_insertion == by_residual
    assert by_residual[1] == -dg/(8*a*a) + g*da/(4*a**3)
    assert z[1] == -g/(8*a*a)
    return {"parent_equals_residual_through_hbar_power": 2+max_order,
            "defect_divided_by_ghost_from_hbar_2_on": list(map(str, by_residual)),
            "classical_elimination_only": str(df), "residual_action_hbar_2": str(z[1])}


def main():
    tick = process_time()
    rows = {}
    for x in map(F, (0, 1, 2)):
        result = check(1+x+x*x, 1+2*x, 1+2*x, F(2), x)
        assert result["defect_divided_by_ghost_from_hbar_2_on"][0] != str(x)
        rows[f"variable_hessian_x={x}"] = result
    rows["flat_hessian_const_quartic"] = check(F(1), F(0), F(3), F(0), F(0))
    rows["flat_hessian_vary_quartic"] = check(F(1), F(0), F(1), F(2), F(0))
    assert rows["flat_hessian_const_quartic"]["defect_divided_by_ghost_from_hbar_2_on"] == ["0"]*5
    assert rows["flat_hessian_vary_quartic"]["defect_divided_by_ghost_from_hbar_2_on"][:2] == ["0","-1/4"]
    output = {"calculation": "formal finite BV Gaussian pushforward", "rows": rows,
              "cpu_seconds": process_time()-tick}
    path = Path(__file__).resolve().with_name("auxiliary-wick.json")
    path.write_text(json.dumps(output, indent=2)+"\n", encoding="utf-8")
    print(path.name, rows["variable_hessian_x=0"], "CPU seconds", output["cpu_seconds"])


if __name__ == "__main__":
    main()
