"""Prepare an isolated copy of the article computations and execute a replay group."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent


def unpack(archive, destination):
    with ZipFile(archive) as source:
        for entry in source.infolist():
            target = (destination / entry.filename).resolve()
            if not target.is_relative_to(destination.resolve()):
                raise ValueError(entry.filename)
        source.extractall(destination)



def verify_distribution():
    manifest = HERE / 'SHA256SUMS'
    rows = [line.split('  ', 1) for line in manifest.read_text(encoding='utf-8').splitlines()]
    listed = {name for digest, name in rows}
    actual = {p.relative_to(HERE).as_posix() for p in HERE.rglob('*')
              if p.is_file() and '__pycache__' not in p.parts and p != manifest}
    if len(listed) != len(rows) or listed != actual:
        raise ValueError(f'Distribution file list differs: {sorted(listed ^ actual)}')
    for digest, name in rows:
        with (HERE / name).open('rb') as stream:
            if hashlib.file_digest(stream, 'sha256').hexdigest() != digest:
                raise ValueError(f'Checksum mismatch: {name}')
    print(f'Verified {len(rows)} distribution files', flush=True)


def verify_native(root):
    source = root / 'I8r13'
    records = json.loads((source / 'provenance/FILES.json').read_bytes())
    files = {}
    for _, _, name, location, size, digest in records:
        if files.setdefault(location, (size, digest)) != (size, digest):
            raise ValueError(f'Conflicting rows for {name}')
    for name, (size, digest) in files.items():
        path = (source / name).resolve()
        if not path.is_relative_to(source) or path.stat().st_size != size:
            raise ValueError(name)
        with path.open('rb') as stream:
            if hashlib.file_digest(stream, 'sha256').hexdigest() != digest:
                raise ValueError(name)
    print(f'Verified {len(records)} logical native inputs in {len(files)} payloads', flush=True)


def prepare(root):
    verify_distribution()
    root.mkdir(parents=True, exist_ok=False)
    for archive in sorted((HERE / 'replays').glob('*.zip')):
        unpack(archive, root / 'work' / archive.stem)
    unpack(HERE / 'native-inputs.zip', root)
    unpack(HERE / 'wave-helpers.zip', root / 'wave')
    verify_native(root)
    geometry = root / 'geometry'
    geometry.mkdir()
    for name in ['spinor_flux', 'magnetic_flux', 'lower_descent', 'classical']:
        shutil.copytree(HERE / name, geometry / name, ignore=shutil.ignore_patterns('__pycache__'))
    shutil.copyfile(HERE / 'leading.py', geometry / 'leading.py')
    # The original f5 evaluator stored its frame in one machine-specific absolute path.
    # Relocate only that literal in the extracted copy and leave its Clifford bytes intact.
    evaluator = root / 'wave/research-14h-2026-11-06/natural-quintic-f5-evaluator/f5_evaluator.py'
    source = evaluator.read_text(encoding='utf-8-sig')
    lines = source.splitlines(keepends=True)
    hits = [i for i, line in enumerate(lines) if line.startswith('CONVENTIONS=Path(')]
    if len(hits) != 1:
        raise ValueError('Unexpected Clifford convention path in physical-wave helper')
    lines[hits[0]] = "CONVENTIONS=Path(__file__).resolve().parents[2]/'clifford-conventions.json'\n"
    evaluator.write_text(''.join(lines), encoding='utf-8')
    print('Prepared native manifest and independent computations in', root, flush=True)


def run(group, root):
    import flint
    if not __debug__ or not hasattr(flint, 'fmpq_mat'):
        raise RuntimeError('Use native python-flint with assertions enabled')
    workspace = root / 'work'
    helpers = root / 'wave/research-14h-2026-11-06'
    # Running on the original author workstation should exercise the distributed helpers too.
    home = root / 'replay-home'
    home.mkdir(exist_ok=True)
    env = dict(os.environ, HOME=str(home), USERPROFILE=str(home), PYTHONUTF8='1',
               PYTHONDONTWRITEBYTECODE='1', OPENBLAS_NUM_THREADS='1',
               I8R13_ARCHIVE=str(root / 'I8r13'),
               I8_FLINT_RUNTIME=str(Path(flint.__file__).resolve().parent.parent))
    env['PYTHONPATH'] = os.pathsep.join([*(str(x) for x in sorted(helpers.iterdir()) if x.is_dir()),
                                         env['I8_FLINT_RUNTIME'], env.get('PYTHONPATH', '')])
    def job(folder, program, *args):
        engine = [shutil.which('node')] if program.endswith('.mjs') else [sys.executable, '-B']
        if not engine[0]:
            raise FileNotFoundError('Node.js is required for the native tensor programs')
        print(f'[{folder}]', program, *args, flush=True)
        subprocess.run([*engine, program, *args], cwd=workspace / folder, env=env, check=True)

    if group in ['geometry', 'geometry-extra']:
        geo = root / 'geometry'
        base = [('', 'leading.py'), ('lower_descent', 'seven_cubic.py'),
                                ('lower_descent', 'confirm_signed_witness.py'),
                                ('lower_descent', 'torsion_units.py'),
                                ('classical', 'check_classical_euler_projection.py'),
                                ('classical', 'check_joint_kernel.py')]
        extra = [('classical', 'check_dimension_zero_conventional_map.py'),
                 ('classical', 'check_q_unrestricted.py'),
                 ('classical', 'check_flux_particular.py'),
                 ('lower_descent', 'k07_character_bounds.py'),
                 ('lower_descent', 'replay_k07_exact.py')]
        for folder, program in (base if group == 'geometry' else extra):
            print(f'[{folder or "geometry"}] {program}', flush=True)
            subprocess.run([sys.executable, '-B', program], cwd=geo / folder, env=env, check=True)
        if group == 'geometry':
            with (geo / 'classical/joint-kernel-certificate.json').open(encoding='utf-8') as stream:
                certificate = json.load(stream)
            blocks = certificate['blocks']
            if (len(blocks) != 1024 or sum(b['g4_rank'] for b in blocks) != 11187
                    or not all(b['rank'] == len(b['columns']) for b in blocks)
                    or sum(b['rank'] for b in blocks) != 11594):
                raise ArithmeticError('Classical four-form and joint mixed-torsion ranks')
            print('Four-form rank lower bound 11187; joint rank 11594.', flush=True)
    elif group == 'check':
        job('phase2-batch2', 'verify_receipts.py')
        job('phase2-batch3', 'check_packet.py', '--rebuild-columns')
        job('phase4-supplement', 'check_supplement.py')
        job('phase3-items1-2', 'check_interfaces.py')
        job('rigidity-exact', 'verify_rows.py')
        job('superspace-finite-sections', 'verify_finite_sections.py')
        job('superspace-finite-sections', 'extract_order2.py', 'classical-flux-input.json')
    elif group == 'interfaces':
        panel = 'phase3-items1-2'
        job(panel, 'n7_panel.py')
        job(panel, 'contact_dimensions.py')
        job(panel, 'contact_frame.py', 'ward-small-frames.pickle')
        job('phase3-class-c', 'check_contact.py')
        orbit = 'phase3-items3-4'
        clifford = 'original/agent1-central/physical/physical-clifford.json'
        job(orbit, 'one_leg.py', 'inputs/onefactor.pkl', clifford)
        job(orbit, 'curvature.py', clifford)
        job(orbit, 'original/internal_generic_fermion_nil_ce2_audit.py')
        job(orbit, 'original/internal_ranktwo_generic_soft_nonzero_normal.py')
    elif group == 'supplement':
        supplement = 'phase4-supplement'
        batch = 'phase2-batch2'
        job('phase2-batch1', 'stage.py', 'regular')
        job(batch, 'layout.py')
        job(supplement, 'stage_supplement.py')
        job(supplement, 'check_witnesses.py')
        job(supplement, 'fivepoint-invariant-consumer.mjs')
        job(supplement, 'coherent_replay.py')
        job(batch, 'original_python.py', 'run2-quintic/cartan_quartic_lines.py')
        shutil.copyfile(workspace / batch / 'stage/audit/workspace/work/run2-quintic/cartan-quartic-lines.json',
                        workspace / supplement / 'cartan-quartic-lines.json')
        job(supplement, 'quartic_rumin.py')
        job(supplement, 'check_supplement.py')
    elif group == 'mixed':
        batch = 'phase2-batch1'
        job(batch, 'stage.py', 'regular')
        job(batch, 'original_m1_ranks.py')
        job(batch, 'original.py', 'm1')
        job(batch, 'independent_m1.py')
        for op in ['m3-poisson', 'm3-beta', 'm3']:
            job(batch, 'original.py', op)
        job(batch, 'independent_m3.py')
        job(batch, 'original.py', 'm4')
        job(batch, 'independent_m4.py')
        job(batch, 'stage.py', 'edge')
        for op in ['detector', 'dual', 'producer', 'consumer']:
            job(batch, 'original_e2.mjs', op)
        job(batch, 'independent_e2_detector.py')
        job(batch, 'independent_e2_network.mjs')
        job(batch, 'stage.py', 'transfer')
        job(batch, 'original.py', 'm3-moment')
        job('phase2-batch2', 'canonical_gauge.py')
    elif group == 'cartan':
        job('phase2-batch2', 'run_batch.py', 'all')
    elif group in ['ward-smoke', 'ward-full']:
        job('phase2-batch3', 'cold_replay.py', *(['--smoke'] if group=='ward-smoke' else []))
    elif group == 'rigidity':
        for script in ['sizes.py','n6.py','lift_n7.py','n7.py']:
            job('rigidity-exact', script)
        job('rigidity-exact','archived_minors.py','8-7-1-2','8-4-0-3','7-5-3-2')
        job('rigidity-exact','independent_ce.py')
        job('rigidity-exact','verify_rows.py')
        job('rank129-full','run.mjs')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('group', choices=['verify','prepare','geometry','geometry-extra','interfaces','supplement','check','mixed','cartan','ward-smoke','ward-full','rigidity'])
    parser.add_argument('directory', type=Path, nargs='?', help='fresh directory for prepare, same directory for runs')
    args = parser.parse_args()
    if args.group == 'verify':
        verify_distribution()
        return
    if args.directory is None:
        parser.error('Specify an extraction directory for this action')
    root = args.directory.resolve()
    if args.group == 'prepare':
        prepare(root)
    else:
        run(args.group, root)

if __name__ == '__main__':
    main()
