"""Seven-wave soft-scalar tests on a putative IIA sextic, over the rationals.

F=L+R has four left and four right flavours. Four-forms use the volume
12345678. The two residual exterior rows are those in verify_six_wave_lift.
No loop integrals or large tensor spaces are used.
"""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations
import verify_six_wave_lift as spin


def mask(indices):
    return sum(1 << i for i in indices)


def wedge_pair(first, second):
    if first & second or (first | second) != 255:
        return 0
    crossings = sum(1 for i in range(8) for j in range(i)
                    if first & (1 << i) and second & (1 << j))
    return (-1)**crossings


def pairing(first, second):
    return sum(c*second.get(255 ^ a, 0)*wedge_pair(a, 255 ^ a) for a, c in first.items())


def matrix_action(matrix, vector, offsets=(0,)):
    terms = [(c, ((True, r+i), (False, r+j)))
             for (i,j), c in matrix.items() for r in offsets]
    return spin.operator_on_vector(terms, vector)


def bracket(x, p):
    """Trace-normalized [x,p] in sl8, using a four-form basis vector p."""
    output = {}
    for i in range(8):
        for j in range(8):
            moved = matrix_action({(i,j): 1}, x)
            c = pairing(moved, {p: 1})
            if i == j:
                c -= Q(1,2)*pairing(x, {p: 1})
            if c:
                output[j,i] = c
    return output


def add_scaled(to, scale, values):
    for component, c in values.items():
        to[component] += scale*c


U, V = 15, 240
H = {(i,i): Q(1 if i < 4 else -1,2) for i in range(8)}
W = {mask((i,j,i+4,j+4)): 1 for i,j in combinations(range(4),2)}
FOUR = [mask(t) for t in combinations(range(8),4)]
WITH_U = {p: bracket({U: 1}, p) for p in FOUR}
WITH_V = {p: bracket({V: 1}, p) for p in FOUR}
WITH_W = {p: bracket(W, p) for p in FOUR}
assert WITH_U[V] == H and pairing(W,W) == 6


def soft_rows(vector, genus, phase, volume_sign, sector):
    """Project the covariant scalar gradient to the forbidden component."""
    rows = defaultdict(Q)
    for p in FOUR:
        nl = (p & 15).bit_count()
        result = defaultdict(Q)
        if nl == 2:
            trace = pairing(W, {p: 1}) / Q(6)
            add_scaled(result, volume_sign*6*genus*trace, vector)
            add_scaled(result, volume_sign*Q(1,2), matrix_action(WITH_W[p],vector,(0,8)))
        elif nl in (1,3):
            add_scaled(result, phase, matrix_action(WITH_U[p],vector,(0,8)))
            add_scaled(result, 1/phase, matrix_action(WITH_V[p],vector,(0,8)))
        else:
            factor = 1/phase if nl == 4 else phase
            add_scaled(result, factor*(6-genus), vector)
            add_scaled(result, factor*Q(-1 if nl == 4 else 1,2),
                       matrix_action(H,vector,(0,8)))
        soft = 255 ^ p
        coeff = wedge_pair(soft,p)
        for m,c in result.items():
            if not c:
                continue
            if sector == 2:
                # Move one residual index to the four soft indices.
                for i in range(8):
                    z, sign = spin.action(soft | (m << 8), ((True,i),(False,8+i)))
                    if sign and (z & 15) == 15:
                        rows[z] += c*sign*coeff
            else:
                # Contract all four first-row indices with the soft four.
                rows[m >> 8] += c*wedge_pair(soft,m & 255)*coeff
    return {m:c for m,c in rows.items() if c}


def torus_check():
    # ad_W has the eigenvalue pair ±2 on the B-shift blocks.
    columns = []
    for p in FOUR:
        if (p & 15).bit_count() != 2: continue
        second = {m:-a for m,a in matrix_action(WITH_W[p], W).items()}
        third = defaultdict(Q)
        for m,a in second.items(): add_scaled(third, a, WITH_W[m])
        assert {k:z for k,z in third.items() if z} == {k:4*z for k,z in WITH_W[p].items()}
        values = {(i*8+j): c for (i,j),c in WITH_W[p].items()}
        columns.append(values)
    # rank of the 36 domain directions = 15 antisymmetric B directions
    null = spin.exact_kernel(columns,64)
    assert 64-len(null) == 15


if __name__ == "__main__":
    torus_check()
    basis = sum([spin.singlets(k) for k in (2,4,6)], [])
    for frame_sign in (1,-1):
        ker = spin.exact_kernel(spin.constraints([spin.normal_rotation(frame_sign)],basis),len(basis))
        assert len(ker) == 1
        physical = spin.combine(ker[0],basis)
        q2 = {m:c for m,c in physical.items() if m.bit_count()==4}
        q3 = {m:c for m,c in physical.items() if m.bit_count()==8}
        assert q2 and all((m & 15).bit_count()==((m>>8) & 15).bit_count()==1 for m in q2)
        assert soft_rows(q2,2,Q(1),1,2)
        assert not soft_rows(q2,3,Q(1),1,2)
        print("Frame",frame_sign,"q=2 demands genus 3 for a nonzero sextic")
        # These projections are Laurent polynomials in the frame phase of
        # degrees -1,0,1. Three distinct nonzero arguments certify identities.
        for v_sign in (1,-1):
            for phase in map(Q,(1,2,3)):
                rows = soft_rows(q3,3,phase,v_sign,3)
                assert rows[15] == -frame_sign*(17*phase+15/phase)+12*v_sign
                assert rows[240] == -frame_sign*(15*phase+17/phase)+12*v_sign
        print("Forbidden 70 yields 17z+15/z and 15z+17/z, versus ±12")
