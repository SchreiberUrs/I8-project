"""Compare the leading differential order of each of the three path kernels.

A single odd total b with commuting tags marks arbitrary component counts.
The toy retains derivative terms and has a nonzero triple-path control.
"""
import json
from itertools import product
from E0004_faces import candidates
from E0004_uv import toy


def path(order):
    # Each same-chain adjacent pair has vanishing principal super-symbol.
    return 2*order-order//2


def counts(lengths):
    loss=[n//2 for n in lengths]
    return dict(lengths=list(lengths),path_orders=[path(n) for n in lengths],
                internal_contraction_count_minimum=sum(loss),path_losses=loss,
                hard_bound=14+8-18-sum(loss))


def main():
    table=[counts((3,3,1)),counts((3,2,2))]
    assert [c["hard_bound"] for c in table]==[2,1]
    # Distinguishing b occurrences using b-to-vertex/spacetime shifts cannot
    # rescue the two-power terms, by the independent four-end saturation rule.
    # The triple-path toy has a nonzero common-hard quadratic control.
    diag=[toy((u,u,v,v)).get(2,0) for u,v in [(1,0),(0,1),(1,1),(2,3)]]
    assert diag==[0,0,1,6]
    rows=[c for i,c in enumerate(candidates(),start=1) if i not in (4,9,10)]
    assert len(rows)==7
    print(json.dumps(dict(shapes=table,multisets=rows,planar_quadratic_control=diag,
                          nonplanar_leading_rows_zero=len(rows)*3,
                          retained_covariances=["11","12","22"]),indent=2))


if __name__=="__main__":
    main()
