"""Exact controls for the ten-plane normal Mellin calculation. Python 3, stdlib."""
import hashlib
import itertools
import json
from fractions import Fraction as F
from functools import lru_cache
from math import comb, factorial, prod
from pathlib import Path

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parents[1]
INPUTS = {
    "work/theorist-ultra/BRIEF-theorist-ultra.md": "66e32431df06669d9dafb1c2b7031806ccb9661df025564609cc9a5791c3c66f",
    "work/paper3/src/main.pdf": "ba8873c1b88728b5c047e451ea828bf2a0d8d7457c2f85aef7098fcf6c1b9dbf",
    "work/paper3/src/sec-classical.tex": "b1a67e9ab12fa9e427fd625bc3550efb72957430299e2c901f4933a89467df2d",
    "work/two-loop-strategy/TWO-LOOP-PROOFS.md": "2c391439af2d3dbf538657d4b4d916542035e412bd54de8e266a4d4df3ca7e7b",
    "loop/two-loop-D/work/THEORY-D1.md": "61b337f77addb9b7d92bc3e0724d0ca608a355c7c7ca214b4c8c7c056709454e",
    "loop/two-loop-B/work/B13-cut-and-radion.md": "c4fac204159a94b2dbbf0db8b8109d1113dd9fc4a8f8bddeac699be2d39a8ec8",
    "loop/two-loop-B/work/B14-susy-source.json": "f608a0d0588ddb53cf6ab58c4e4f553c395fe27e51a20b8ce108c4a8aead5318",
    "loop/two-loop-B/work/B14-hard-sources.json": "72ff55e2bc5ea8989604525c0fc2b3a76c83ec6bfca95c4b752df0bbdf46bcc4",
}


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def beta(i, j):
    return F(factorial(i-1)*factorial(j-1), factorial(i+j-1))


def sphere(coords, dimension=12):
    counts = [coords.count(i) for i in set(coords)]
    if any(count % 2 for count in counts):
        return F(0)
    numerator = prod(prod(range(1, count, 2)) for count in counts)
    return F(numerator, prod(range(dimension, dimension+len(coords), 2)))


def scalar_controls():
    # cotangent partial fractions: sum' n^-2 = pi^2/3.
    # Expanding the product of the two coth series at infinity.
    samples = {}
    for a, b in [(1, 1), (2, 3), (3, 7)]:
        physical = F(1, a*b)
        large = F(1, 3*a*a) + F(1, 3*b*b)
        samples[f"{a},{b}"] = str(physical-large)
    assert samples["1,1"] == "1/3" and samples["2,3"] == "5/108"
    cold = [(-1)**j*beta(3+j, 3+j)/beta(3, 3) for j in range(8)]
    assert cold[0] == 1 and cold[1] == -F(3, 14)
    for j in range(1, len(cold)):
        assert cold[j]/cold[j-1] == -F((j+2)**2, (2*j+5)*(2*j+4))
    assert beta(3, 3)/4 == F(1, 120)
    return {"bouquet_in_pi_squared_units": samples,
            "cold_bubble_series_normalized": list(map(str, cold)),
            "sunset_axis_multiplier_in_pi7_units": str(F(1, 3)*beta(3, 3)/4)}


def susy_source_sphere(gram, axis):
    # Degree ten in a unit tangential transfer with arbitrary rational diagonal
    # numerator. Replace the physical normal square by z0^2+z1^2 in the two
    # auxiliary radial coordinates. Fixed-charge coefficient = sphere mean / 5!.
    enlarged = gram[:10] + [gram[10], gram[10]]
    result = F(0)
    for k in range(6):
        coefficient = (-1)**(5+k)*comb(5+k, 2*k)*2**(2*k)
        for i, weight in enumerate(enlarged):
            result += coefficient*weight*sphere([axis]*(2*k)+[i, i])
    return -result/factorial(5)


def metric_bubble():
    return sum((-1)**(4+k)*comb(4+k, 2*k)*2**(2*k)*sphere([0]*(2*k))
               for k in range(5))/factorial(5)


def angular_box(s, t):
    # Routes K, K+p1, K+p1+p2, K-p4. Null p_i and sum p_i=0.
    dot = ((0, s/2, -t/2), (s/2, s, s/2), (-t/2, s/2, 0))

    @lru_cache(maxsize=None)
    def pairings(legs):
        if not legs:
            return F(1)
        if len(legs) % 2:
            return F(0)
        return sum(dot[legs[0]][legs[j]]*pairings(legs[1:j]+legs[j+1:])
                   for j in range(1, len(legs)))

    terms = []
    for i in range(3):
        # Each step in (2 K.p + p^2)^h chooses either a linear or quadratic term.
        family = []
        for l in range(5):
            for q in range((4-l)//2+1):
                coeff = (-1)**(l+q)*comb(l+q, q)*2**l*dot[i][i]**q
                if coeff:
                    family.append((l+2*q, (i,)*l, coeff))
        terms.append(family)
    total = F(0)
    for choices in itertools.product(*terms):
        if sum(x[0] for x in choices) == 4:
            legs = sum((x[1] for x in choices), ())
            total += prod(x[2] for x in choices)*pairings(legs)/prod(range(12, 12+len(legs), 2))
    return total/factorial(5)


def physical_controls():
    prior = json.loads((PROJECT/"loop/two-loop-B/work/B14-susy-source.json").read_text())
    weights = list(map(F, prior["diagonal_momentum_sewing"]))
    observed = [susy_source_sphere(weights, i) for i in range(10)]
    for i, expected in prior["coefficient_of_transfer_squared_to_fifth"].items():
        assert observed[int(i)] == F(expected)
    prior_metric = json.loads((PROJECT/"loop/two-loop-B/work/B14-hard-sources.json").read_text())
    assert metric_bubble() == F(prior_metric["massive_bubble_Taylor_before_tower"])
    assert -F(1, 2)*metric_bubble()*(9**4-5**4)/9 == F(prior_metric["fully_polarized_two_source_vertex_block"])
    for a, b in [(1, 0), (0, 1), (1, 1), (3, -7)]:
        s, t = F(a), F(b)
        u = -s-t
        for x, y in [(s, t), (t, u), (u, s)]:
            assert angular_box(x, y) == (4*x*x+2*x*y+4*y*y)/(2*factorial(7))
        assert angular_box(s, t)+angular_box(t, u)+angular_box(u, s) == (s*s+t*t+u*u)/1440
    # Standard massless ten-dimensional two-body cut after dropping couplings and K4.
    av_inv = F(7, 6)
    for c in [F(0), F(3, 5), F(1)]:
        placement = 3*av_inv+c*c*(av_inv-1)+(1-c*c)/8
        assert placement == (87+c*c)/24
    continuum = F(87*100**6+100**4*(-80+20)**2, 5160960)
    assert continuum == F(50781250, 3)
    return {"box_cyclic_sum_per_sigma2": "1/1440",
            "metric_bubble": str(metric_bubble()), "susy_source_all_axes": list(map(str, observed)),
            "real_cut_at_100_minus80_minus20_in_pi_minus4_units": str(continuum)}


if __name__ == "__main__":
    for filename, expected in INPUTS.items():
        actual = digest(PROJECT/filename)
        if actual != expected:
            if filename == "loop/two-loop-D/work/THEORY-D1.md":
                # Track D appended an erratum. Verify the complete original byte
                # sequence cited in Memos 1-2, and report the current hash separately.
                content = (PROJECT/filename).read_bytes()
                if (hashlib.sha256(content[:22891]).hexdigest() == expected
                        and content[22891:].lstrip().startswith(b"---\n\n## Erratum")):
                    continue
            raise ValueError(f"input changed: {filename} expected {expected} got {actual}")
    report = {"inputs_sha256": INPUTS, "script_sha256": digest(Path(__file__)),
              "current_inputs_sha256": {k: digest(PROJECT/k) for k in INPUTS},
              "scalar": scalar_controls(), "component_controls": physical_controls()}
    print(json.dumps(report, sort_keys=True, indent=2))
