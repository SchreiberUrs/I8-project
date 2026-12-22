"""Fourth normal jet of the six R1 incidences on a connected theta.

Ten external attachments give four, four and five propagators along the three
arms. All ordinary momentum and spin algebra is integral. The selected symbol
has five internal R1 derivatives and one external derivative. No periods or
sums over physical graphs are computed.
"""
from functools import lru_cache
from hashlib import sha256
from itertools import product
import json
import physical_gravitino_cut  # Provides the established read-only flint path.
from flint import fmpz_mat
from A0016_geometry import rref


FLOWS = ((1,0),(0,1),(-1,-1))
RANK9 = (5,6,7,8,9,0,1,2,10)
EXP = (1,1,1,1,1,0,0,0,1)
COEFF = (-1,-1,-1,-2,-2,-1,-1,-1,-2)


def integer_vector(seed,label):
    raw=sha256(f'Cartan theta {seed} {label}'.encode()).digest()
    return tuple((raw[j]%11)-5 for j in range(11))


def negate_sum(a,b):
    return tuple(-x-y for x,y in zip(a,b))


def theta(seed):
    groups=[]
    for i,n in enumerate((4,4,5)):
        groups.append([integer_vector(seed,(i,j)) for j in range(n)])
    for j in (0,-1):
        groups[2][j]=negate_sum(groups[0][j],groups[1][j])
    external=[[tuple(a-b for a,b in zip(x,y)) for x,y in zip(path,path[1:])] for path in groups]
    assert all(sum(p[j] for group in external for p in group)==0 for j in range(11))
    return groups,external


def r0_vertex(a,b):
    # Plane projection in a Witt frame, with the common h and t stripped.
    return a[3]*b[4]-a[4]*b[3]


def spin_row(v,flow):
    return tuple(x*c for c in flow for x in v)


def b_rows(paths,t):
    return [spin_row([a*t**k*p[j] for a,k,j in zip(COEFF,EXP,RANK9)],flow)
            for path,flow in zip(paths,FLOWS) for p in path]


def rrow(j,flow):
    return spin_row([-int(i==5+j) for i in range(9)],flow)


def angular(i,j):
    return [((i,3+j),1),((j,3+i),1)]


def sign_wedge(indices):
    if len(set(indices))!=len(indices):
        return 0
    return (-1)**sum(a>b for i,a in enumerate(indices) for b in indices[i+1:])


@lru_cache(None)
def angular_weight(pairs):
    # All exterior signs relative to interleaved orientation.
    ans=0
    for a,b,c in product(*(angular(i,j) for i,j in pairs)):
        ans+=sign_wedge(a[0]+b[0]+c[0])
    return -ans


def local_test(seed,t):
    paths,external=theta(seed)
    # The middle insertion on arm 2 takes the external spin direction.
    marked=(2,1)
    plain=1
    for i,path in enumerate(paths):
        for j in range(len(path)-1):
            if (i,j)!=marked:
                plain*=r0_vertex(path[j],path[j+1])
    b=b_rows(paths,t)
    assert len(b)==13
    @lru_cache(None)
    def det(i,j,k,l,m):
        return int(fmpz_mat(b+[rrow(i,FLOWS[0]),rrow(j,FLOWS[1]),
                               rrow(k,(-1,0)),rrow(l,(0,-1)),rrow(m,FLOWS[2])]).det())
    sliced=angular_weight(((0,0),(1,1),(2,2)))*det(0,0,1,1,2)
    complete=0
    for i,j,k,l,m in product(range(3),repeat=5):
        factor=angular_weight(((i,j),(k,l),(m,2)))
        if factor:
            complete+=factor*det(i,j,k,l,m)
    # Common factors from R0 normalization, R1 anti-symmetrizers and the
    # unit external derivative are explicit. Keep them out of the sign test.
    return dict(seed=seed,t=t,ordinary_R0_numerator=plain,diagonal_marked_D_det=sliced,
                full_five_internal_one_external_spin_sum=complete,
                distinct_evaluated_minors=det.cache_info().currsize)


def run():
    found=[]
    for seed in range(100):
        row=local_test(seed,1)
        if row['ordinary_R0_numerator'] and row['full_five_internal_one_external_spin_sum'] and row['diagonal_marked_D_det']:
            found.append(row)
            if len(found)==2:break
    assert len(found)==2
    for row in found:
        for t in (-2,3):
            other=local_test(row['seed'],t)
            for key in ('diagonal_marked_D_det','full_five_internal_one_external_spin_sum'):
                assert other[key]==row[key]*t**12
    # m=3*3 for the R1R1 vertices, +9 R0R0 and +13 b0:
    bare=3*3+9+13
    assert bare==31
    effective=bare-4-12
    assert effective==15 and effective-5==10
    # Multiplying by t^4 and the discrepancy volume t^4 dt gives dt/t^7,
    # whose integral on a normal circle is zero.
    return dict(paths=[4,4,5],external_slots=10,loop_spin_D=18,external_spin_D=1,
                Cederwall_same_input_R1_collision=0,
                endpoint_remaining_max_independent_loop_D=17,
                raw_normal_pole=bare,two_loop_measure_zero_order=4,
                quotient_spin_D_zero_order=12,effective_normal_pole=effective,
                normal_jet_tested=4,normal_circle_integrand_power=4+4-effective,
                fourth_normal_jet_residue=0,first_holomorphic_test_degree_hit=effective-5,
                exact_control_fixtures=found)


if __name__=='__main__':
    print(json.dumps(run(),indent=2))
