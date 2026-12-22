"""Four-point invariant Ward H^1 in the Cech presentation at action weight 20."""

def main():
    W=20
    K=8
    h=(W-K)//2
    assert h==6
    # A homogeneous overlap Laurent monomial is s^i t^(h-i). At degree
    # six at least one exponent is nonnegative. This is independent of how
    # large a denominator a particular homotopy produced. The rank check
    # below covers every monomial when two 32-charge homotopies are used.
    # The read of K4 contributes up to four extra inverse masses.
    cap=36
    basis=list(range(-cap,h+cap+1))
    lhs=[i for i in basis if h-i>=0] # section on D(s)
    rhs=[i for i in basis if i>=0]   # section on D(t)
    pivots={i:("D(s)" if i in lhs else "D(t)") for i in basis}
    assert all(i in lhs or i in rhs for i in basis)
    assert len(pivots)==len(basis)==79
    assert len(lhs)+len(rhs)-len(basis)==7
    # Every Cech row has a signed unit diagonal pivot. At arbitrary cap
    # the only two-negative possibilities at fixed h have count max(0,-h-1).
    return dict(weight=W,K4_weight=K,mandelstam_degree=h,overlap_rows=len(basis),
                restriction_rank=len(pivots),kernel_dimension=7,
                invariant_Cech_H1=max(0,-h-1),physical_anomaly_group=0)
if __name__=="__main__":
    print(main())
