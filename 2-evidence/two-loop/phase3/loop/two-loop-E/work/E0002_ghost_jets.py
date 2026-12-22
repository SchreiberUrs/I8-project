"""All 11^3 first-jet entries in one vector output row, with source derivative.
The three invariant tensors are tested separately before using covariance.
"""
import json
from fractions import Fraction as Q
from E0002_ghost import AXES, I, METRIC, functional, gamma_coeff, metric, pairing


def project_separated(t,left,right):
    return sum(x*(1+int(l==m))*y*t.get((l,m,u,v),0)
               for (l,m),x in left.items() for (u,v),y in right.items())


def project_mixed(t,left,right):
    total = 0
    for (l,u),x in left.items():
        for (m,v),y in right.items():
            if u != v:
                pos = (min(l,m),max(l,m),min(u,v),max(u,v))
                total += (1 if u<v else -1)*x*y*(1+int(l==m))*t.get(pos,0)
    return total


def main():
    t,v,_ = functional(I)
    norm = pairing(t,v)
    tested,nonzero = 0,0
    for a in AXES:
        for d in AXES:
            for n in AXES:
                leg = sum(Q(METRIC[n]*metric((a,b)),4)*
                          project_separated(t,gamma_coeff((a,b),'lambda'),gamma_coeff((b,d,n),'theta'))
                          for b in AXES) / norm
                source = metric((a,n))*project_mixed(t,gamma_coeff((d,),'mixed'),
                                                    gamma_coeff((a,n),'mixed'))/norm
                # u^d d_d v^i, u_n d^i v^n, u^i div(v), with u^a=1.
                A = int(a == d and n == I)
                B = int(d == I and a == n)*METRIC[a]*METRIC[I]
                C = int(a == I and d == n)
                shear = A+B  # u^j (partial_j v^i + partial^i v_j)
                assert leg == Q(-A+B,40) and source == Q(-A+C,80)
                assert leg+source-Q(shear,40)-Q(C,80) == -Q(A,16)
                nonzero += int(bool(leg or source))
                tested += 1
    print(json.dumps(dict(target_axis=I,first_jet_entries=tested,active_pairs=nonzero,
        leg_coefficients=["-1/40","1/40","0"],
        dual_source_coefficients=["-1/80","0","1/80"],
        bracket_after_free_metric_coboundary="-1/16",
        local_ghost_coordinate_terms=["h^i_j c^j / 40","tr(h) c^i / 160"]),indent=2))


if __name__ == "__main__":
    main()
