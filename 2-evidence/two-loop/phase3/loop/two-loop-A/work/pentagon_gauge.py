"""Check longitudinal internal-gravitino decoupling at all five Pauli vertices."""
import json
from itertools import permutations
from pathlib import Path
import physical_gravitino_cut as c

WORK=Path(__file__).resolve().parent


def gauge_column(k):
    return c.fmpz_mat(c.np.concatenate([c.SIG[a]*k[a]*c.EYE for a in c.AXES],axis=0).tolist())


def main():
    ps,ks=c.momenta(c.vector({2:3,7:5}))
    refs=[next(q for q in ps if c.dot(q,k)) for k in ks]
    ns=[c.cut_projector(k,q)[0] for k,q in zip(ks,refs)]
    gauges=[gauge_column(k) for k in ks]
    checks=[]
    for i,(p,w) in enumerate(zip(ps,c.POLS)):
        x=c.pauli(p,w)
        j=(i+1)%5
        left=gauges[i].transpose()*x*ns[j]
        right=ns[i]*x*gauges[j]
        assert left==c.fmpz_mat(32,352) and right==c.fmpz_mat(352,32)
        checks.append([left.nrows(),left.ncols(),right.nrows(),right.ncols()])
    possible=[]
    for perm in permutations(range(5)):
        k=ks[0]
        for j in perm:
            k=c.add(k,ps[j])
            if c.dot(k,k):
                break
        else:
            possible.append(perm)
    assert possible==[(0,1,2,3,4)]
    print(json.dumps(dict(on_shell_gauge_checks=checks,
                          cyclic_orders_from_fixed_routing=possible),indent=2))


if __name__=='__main__':
    main()
