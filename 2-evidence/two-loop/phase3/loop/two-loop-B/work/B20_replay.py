"""Authenticate the B20 comparison and repeat its fourteen calculations serially."""
import argparse
from fractions import Fraction as Q
from hashlib import sha256
from importlib.metadata import version
import json
from math import factorial
import os
from pathlib import Path
import subprocess
import sys
from time import perf_counter

from B19_replay import check as check_predecessor, check_controls, digest
from B20_projectors import WORK

TRACK = WORK.parent
A = TRACK.parent / 'two-loop-A'
A5 = A / 'work/A0005-certificate.json'
MANIFEST = WORK / 'B20-manifest.json'
VERIFICATION = WORK / 'B20-verification.json'
JOBS = (
    'inputs', 'projectors', 'four_graviton', 'pauli', 'source_bubble',
    'cs_volume', 'cs_contact', 'projected_cs', 'cs_evanescent', 'conditional',
    'forest_bubbles', 'edge_collapse', 'wick_sources', 'comparison_tests',
)
FIXED = {
    A5: '99fafb1cb697d6dccc5c2821da62a03758c9c92cca4760bb4ac1844f09df8230',
    WORK / 'B19-manifest.json': '88e2b7c237e4be8efd9912437b092f9040080cb0021af7bbb187ea30c227837d',
    WORK / 'B19-verification.json': 'a5c4d83c89fa46b8218119e73a38434e7eae5005db5af5bdda855bf2382d0b47',
    TRACK / 'outbox/REPORT-B-0019.md': 'cf61d28bb9c8f7a080b31663347bbc823755265c9681675e82876b272c8603e6',
    WORK / 'B20-comparison-inputs.zip': '03f8c6ec4730a73fc263443042d55e596cb6d7c3cedf5d72ed32b014a338baad',
}


def load_json(path):
    return json.loads(path.read_bytes())


def receipt(name):
    return load_json(WORK / ('B20-' + name + '.json'))


def seal(path, data):
    raw = (json.dumps(data, indent=2, sort_keys=True) + '\n').encode('utf-8')
    if path.exists():
        assert raw == path.read_bytes(), path
    else:
        with path.open('xb') as stream:
            stream.write(raw)


def inventory():
    paths = set(FIXED)
    for path in WORK.glob('B20*'):
        if path.suffix in {'.py', '.md', '.json', '.zip'}:
            paths.add(path)
    paths.difference_update((MANIFEST, VERIFICATION))
    paths.add(TRACK / 'inbox/INSTR-B-0020.md')
    paths.update((TRACK / 'outbox').glob('NOTE-B-0020-*.md'))
    paths.update(WORK.glob('B19-pauli-endpoints-*-full.bin.gz'))
    paths.update(WORK / name for name in ('B19_replay.py', 'B19_pauli_data.py', 'B19_pauli_sew.py',
                                          'B19-pauli-inputs.json', 'B19-pauli-sunset.json',
                                          'B19-protocol-snapshot.md'))
    for fixture in load_json(WORK / 'B19-pauli-inputs.json')['fixtures']:
        paths.add(A / 'work' / fixture['file'])
    # The 59-entry A5 certificate predates two controller edits to the folder listing.
    # Reconstruct its protocol edition from the sealed historical text.
    for name, expected in load_json(A5)['sha256'].items():
        if name == '../PROTOCOL.md':
            lines = (WORK/'B19-protocol-snapshot.md').read_bytes().splitlines(True)
            tags = (b'two-loop-C/', b'two-loop-D/')
            edited = b''.join(line for line in lines if not line.lstrip().startswith(tags))
            assert sha256(edited).hexdigest() == expected, name
        else:
            path = (A / name).resolve()
            assert digest(path) == expected, name
            paths.add(path)
    return dict(sorted((os.path.relpath(p, TRACK).replace('\\', '/'), digest(p)) for p in paths))


def consistency():
    three = receipt('projected-cs')
    contact = receipt('cs-contact')
    direct = receipt('cs-evanescent')
    scalar = receipt('cs-volume')
    ap, am, mp = ([Q(v) for v in three[name]] for name in
                  ('finite_ambient_minus_plane','finite_ambient_minus_projected','finite_projected_minus_plane'))
    poles = list(map(Q, three['ordinary_poles']))
    for x, y, z in zip(ap, am, mp, strict=True):
        assert x == y + z
    for row in (ap, am, mp, poles):
        assert row[2] == -(row[0] + row[1]) / 2
    assert ap == [Q(contact[k]) for k in ('same_edge_finite_over_pi','different_edges_finite_over_pi','weighted_total_over_pi')]
    assert mp == list(map(Q, direct['direct_projected_minus_plane']))
    assert list(map(Q, scalar['weighted_total'])) == [poles[2], ap[2]]
    assert poles[2] == Q(7,598908744720)
    assert contact['number_of_nonzero_marked_integrals'] == [421,37500]
    for s, t, u, value, diff in receipt('four-graviton')['residue_samples_and_finite_ambient_minus_plane']:
        assert s+t+u == 0 and Q(diff) == 0
        assert Q(438*(s**6+t**6+u**6)-53*(s*t*u)**2,48*5791500) == Q(value)
    for row in receipt('pauli')['cases']:
        d = {name:Q(v) for name,v in row['finite_ambient_minus_plane_over_pi'].items()}
        assert d['fixed'] == 0 and d['one'] and d['two'] == 4*d['one'] and d['three_halves'] == Q(9,4)*d['one']
        assert row['complete_signed_assignments'] == 96 and row['virtual_indices'] == [66,66,165]
    src = receipt('source-bubble')
    assert sum(Q(v) for _,_,v in src['bubble_terms']) == Q(src['common_finite_over_pi_to_three_halves']) == Q(1447,221184)
    graph = receipt('conditional')
    assert sum(row[2] for row in graph['invariant_moments']) == 660
    assert sum(row[1] for row in graph['open_W2_tensor_tests']) == 1485
    plane = receipt('forest-bubbles')
    assert list(map(Q,plane['signed_joint_minus_product_linear_over_pi_cubed'])) == [Q(1,120795955200),-Q(1,120795955200)]
    identities = receipt('edge-collapse')
    assert identities['plane_equalities'] == identities['ambient_contact_equalities'] == 5040
    wick = receipt('wick-sources')
    assert wick['rooted_tests'] == [1344,2688] and len(wick['inputs']) == 6
    for name, (script_hash, data_hash) in wick['inputs'].items():
        assert digest(A/'work'/('A0005_'+name.replace('-','_')+'.py')) == script_hash
        assert digest(A/'work'/('A0005-'+name+'.json')) == data_hash
    examples = receipt('comparison-tests')
    assert examples['source_kernel_tenth_derivative'] == str(factorial(9))+'/z'
    assert examples['spurious_divisor']['stu_at_divisor'] == [1,0]
    assert examples['spurious_divisor']['s2_plus_t2_plus_u2_at_divisor'] == [0,0]


def check():
    check_controls()
    for path, expected in FIXED.items():
        assert digest(path) == expected, path
    files = inventory()
    assert files == load_json(MANIFEST)
    prior = check_predecessor()
    consistency()
    if VERIFICATION.is_file():
        v = load_json(VERIFICATION)
        assert v['manifest_sha256'] == digest(MANIFEST) and v['manifest_entries'] == len(files)
        assert [r['script'] for r in v['runs']] == ['B20_'+name+'.py' for name in JOBS]
        assert tuple(v['predecessor_counts']) == prior and v['nested_A5_source_replays'] == 6
    print('B20 manifest', digest(MANIFEST), 'entries', len(files), flush=True)
    return prior


def batch():
    rows = []
    for name in JOBS:
        check_controls()
        script = 'B20_'+name+'.py'
        t = perf_counter()
        print('BEGIN', script, flush=True)
        with subprocess.Popen([sys.executable,'-X','utf8','-B',str(WORK/script),'--verify'],cwd=WORK) as child:
            while True:
                try:
                    code = child.wait(timeout=15)
                    break
                except subprocess.TimeoutExpired:
                    try:
                        check_controls()
                    except SystemExit:
                        child.terminate()
                        child.wait()
                        raise
        if code:
            raise RuntimeError(script,code)
        rows.append(dict(script=script, argument='--verify', seconds=round(perf_counter()-t,3)))
        print('PASS', script, rows[-1]['seconds'], flush=True)
    return rows


def main():
    if not __debug__:
        raise RuntimeError('Enable Python assertions.')
    p = argparse.ArgumentParser()
    p.add_argument('mode',choices=('first','check','full'),nargs='?',default='check')
    args = p.parse_args()
    check_controls()
    if args.mode == 'first' and not VERIFICATION.exists():
        runs = batch()
        seal(MANIFEST, inventory())
        prior = check()
        seal(VERIFICATION, dict(manifest_sha256=digest(MANIFEST), manifest_entries=len(load_json(MANIFEST)),
             predecessor_counts=list(prior), pinned_A5_certificate_entries=len(load_json(A5)['sha256']),
             B20_replays=len(runs), nested_A5_source_replays=6, runs=runs,
             sequential_child_seconds=round(sum(r['seconds'] for r in runs),3),
             python=sys.version, numpy=version('numpy')))
    elif args.mode == 'full':
        check()
        batch()
    check()
    print('B20 signed replay receipt', digest(VERIFICATION), flush=True)


if __name__ == '__main__':
    main()

