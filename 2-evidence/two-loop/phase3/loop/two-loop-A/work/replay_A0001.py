"""Replay INSTR-A-0001 with the Python standard library. Run with -B."""
import gzip
import hashlib
import importlib.util
import io
import json
from fractions import Fraction as F
from math import lcm, prod
from pathlib import Path
from zipfile import ZipFile

WORK = Path(__file__).resolve().parent
PUBLIC = WORK.parents[3] / 'I8'
EVIDENCE = PUBLIC / '2-evidence'
GATE = EVIDENCE / 'two-loop' / 'gateA'
PACKET = EVIDENCE / 'order-three-code' / 'certificates.zip'
HASHES = {}


def digest(data):
    return hashlib.sha256(data).hexdigest()


def member(archive, name):
    data = archive.read(name)
    HASHES[name] = digest(data)
    return data


def bridge():
    path = GATE / 'A2-clifford-lab.py'
    spec = importlib.util.spec_from_file_location('i8_charge', path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def spin_sign(mask):
    return (-1) ** mask.bit_count()


def vector_sign(axis):
    return -1 if axis == 10 else 1


def reflect_state(state):
    fermionic, values = state
    if fermionic:
        return 1, {(a, m): vector_sign(a) * spin_sign(m) * v
                   for (a, m), v in values.items()}
    h, c = values
    return 0, ({(a, b): vector_sign(a) * vector_sign(b) * v for (a, b), v in h.items()},
               {mask: (1 if mask & (1 << 10) else -1) * v for mask, v in c.items()})


def parity_checks():
    c = bridge()
    for a in range(11):
        for m in range(32):
            s = {m: 1}
            left = c.gamma(10, c.gamma(a, c.gamma(10, s)))
            right = {n: -vector_sign(a) * x for n, x in c.gamma(a, s).items()}
            assert left == right
    for m in range(32):
        for n in range(32):
            assert c.bil(c.gamma(10, {m: 1}), c.gamma(10, {n: 1})) == -c.bil({m: 1}, {n: 1})
    # Exercise h, C, psi, and their indices parallel and transverse to e0.
    states = [(0, ({(2, 10): 1, (10, 2): 1, (1, 1): 3}, {})),
              (0, ({}, {14: 1, (1 << 10) | 3: -2})),
              (1, {(2, 0): 1, (10, 7): -2, (5, 31): 3, (4, 3): 1})]
    p = {0: 1, 5: -2, 10: 2}
    rp = {a: vector_sign(a) * x for a, x in p.items()}
    for state in states:
        for m in range(32):
            actual = reflect_state(c.charge(p, {m: 1}, state))
            expected = c.charge(rp, {m: spin_sign(m)}, reflect_state(state))
            assert actual == expected
    negatives = [31] + [31 ^ (1 << i) for i in range(5)]
    volume = prod(map(spin_sign, negatives))
    pure_ghost = spin_sign(0)
    bottom_psi = spin_sign(15)
    external_top_test = (-1) ** 9 * bottom_psi
    physical_character = external_top_test * volume * pure_ghost
    assert (volume, external_top_test, physical_character) == (-1, -1, 1)
    assert c.quintic_characteristic_bridge()[1] == -2
    return dict(gamma_tests=352, bilinear_tests=1024, charge_covariance_tests=96,
                negative_volume=volume, nine_C_one_psi=external_top_test,
                pure_ghost=pure_ghost, restored_character=physical_character)


def sew(d9, dual):
    # Read each keyed seven-leg fixture singly. This avoids materializing
    # the entire archive of nested momentum arrays as Python objects.
    data = gzip.decompress(member(d9, 'd9-seven-evaluation-map.json.gz')).decode('ascii')
    decoder = json.JSONDecoder()
    begin = data.index('"frames":[') + len('"frames":[')
    frame_sectors = []
    while data[begin] != ']':
        frame, end = decoder.raw_decode(data, begin)
        nv, nf = map(len, frame)
        assert nv + nf == 7 and nf in (5, 7)
        frame_sectors.append(nf)
        begin = end + (data[end] == ',')
    rows, _ = decoder.raw_decode(data, data.index('"rows":') + len('"rows":'))
    labels, _ = decoder.raw_decode(data, data.index('"labels":') + len('"labels":'))
    covector, _ = decoder.raw_decode(data, data.index('"raw_covector":') + len('"raw_covector":'))
    assert labels == dual['spectrum']
    a = list(map(int, covector))
    assert a == list(map(int, dual['raw_integer_covector']))
    values = {}
    denominators = {}
    for nf in (5, 7):
        denominators[nf] = int(member(d9, f'd9-physical-coefficients-{nf}.txt').splitlines()[0])
        for line in member(d9, f'd9-daughter-values-{nf}.txt').splitlines():
            i, y, *_ = map(int, line.split())
            assert i not in values and frame_sectors[i] == nf
            values[i] = y
    assert len(values) == len(frame_sectors)
    den = lcm(*denominators.values())
    totals = {5: F(0), 7: F(0)}
    frozen = json.loads(member(d9, 'd9-mixed-result.json'))
    assert len(a) == len(rows) == len(frozen['physical_rows']) == 262
    for coefficient, row, expected in zip(a, rows, frozen['physical_rows']):
        parts = {5: 0, 7: 0}
        for idx, weight in row:
            nf = frame_sectors[idx]
            w = F(weight) * 8
            assert w.denominator == 1
            parts[nf] += w.numerator * values[idx] * (den // denominators[nf])
        assert F(sum(parts.values()), 8 * den) == F(expected)
        for nf in parts:
            totals[nf] += F(coefficient * parts[nf], 8 * den)
    value = sum(totals.values())
    assert value == F(dual['value']) == F(frozen['physical_value'])
    assert value.denominator == 1 and value < 0 and value.numerator % 1009 == 950
    assert digest(str(value).encode('ascii')) == 'c406634df10698e96a124fabbbd43597836eec2ec05fb922325782b814a839b1'
    return dict(rows=len(rows), frames=len(values), frames_by_seven_form_count={
        nf: frame_sectors.count(nf) for nf in totals}, daughter_contributions={
        nf: str(totals[nf]) for nf in totals}, source=str(value),
        physical_parity_even=str(value), physical_parity_odd='0')


def main():
    assert __debug__, 'Enable assertions'
    paths = [PACKET, Path(__file__), GATE / 'A2-clifford-lab.py', GATE / 'GATE-A.md',
             GATE / 'GATE-A2.md', GATE / 'A2-EXACT-RECEIPT.json',
             EVIDENCE / 'two-loop' / 'TWO-LOOP-STAGE1.md', EVIDENCE / 'CLAIMS.yaml']
    paths.extend(PUBLIC / '1-papers' / 'src' / 'order-three' / name
                 for name in ('component.tex', 'symbol.tex', 'sewing.tex'))
    for path in paths:
        with path.open('rb') as stream:
            HASHES[path.relative_to(PUBLIC).as_posix() if path.is_relative_to(PUBLIC)
                   else path.name] = hashlib.file_digest(stream, 'sha256').hexdigest()
    parity = parity_checks()
    with ZipFile(PACKET) as z:
        prefix = 'certificates/order3-diagnostics/'
        with ZipFile(io.BytesIO(member(z, prefix + 'D2-audit.zip'))) as d2:
            dual = json.loads(member(d2, 'd2-source-only-dual.json'))
        with ZipFile(io.BytesIO(member(z, prefix + 'ordinary-transfer/D9-ordinary-ten-wave.zip'))) as d9:
            result = sew(d9, dual)
    sectors = [(loops, n) for loops in range(3) for n in range(4) if 3 * loops + 2 * n == 6]
    assert sectors == [(0, 3), (2, 0)]
    assert F(2, 96**3) == F(1, 442368)
    assert result['source'] == str(json.loads((GATE / 'A2-EXACT-RECEIPT.json').read_bytes())['source_integer'])
    print(json.dumps(dict(grading=sectors, reflection=parity, **result, sha256=HASHES), indent=2))


if __name__ == '__main__':
    main()
