"""Controller-gated production of S3 at 67108819 only, in Ubuntu."""

import fcntl
import hashlib
import json
import os
import re
import shlex
import shutil
import signal
import subprocess
import tarfile
import time
from datetime import datetime, timezone
from pathlib import Path

BASE = Path('/home/us13/i8theta-s3p3')
P2_HOME = Path('/home/us13/i8theta-1.1')
WORK = Path('/mnt/c/Users/us13/Dropbox/nLab materials/I8-workspace/work')
P2 = WORK / 's3-run-p2'
PROJECT = WORK / 's3-run-p345'
STAGE = PROJECT / 'staging'
SEALS = WORK / 'char0/outbox'
PACKAGE = BASE / 'package-v1.1'
OUT = BASE / 'OUT-67108819-o2'
PRIME = 67108819
TOTAL = 6720
SHAPES = ('166', '256', '346', '355', '445')
THREADS = {'OMP_NUM_THREADS': '1', 'OPENBLAS_NUM_THREADS': '1', 'MKL_NUM_THREADS': '1'}
RATE = re.compile(r'placements per second: ([\d.]+) over .*?done ([\d.]+)%; left ([^;]+);')
ERROR = re.compile(r'Traceback \(most recent call last\)|\b\w*Error:|^AssertionError\b|Segmentation fault|Fatal Python error|^Killed\b|workers end without finishing', re.I)
STEP = 1
BOOT_ID = Path('/proc/sys/kernel/random/boot_id').read_text().strip()


class GateFailed(Exception):
    pass


class StopRequested(Exception):
    pass


def utc():
    return datetime.now(timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ')


def record(message):
    with (PROJECT / 'RUN-LOG.md').open('a', encoding='utf-8') as file:
        file.write(f'\n{utc()}  {message}\n')


def digest(path):
    with path.open('rb') as file:
        return hashlib.file_digest(file, 'sha256').hexdigest()


def unit_files():
    return [p for p in OUT.glob('s3_*.npz') if not p.name.endswith('.tmp.npz')]


def update(status, message, **values):
    data = dict(status=status, updated_utc=utc(), step=STEP, progress=message, boot_id=BOOT_ID,
                prime=PRIME, orientations=[2], units_completed=len(unit_files()), total_units=TOTAL,
                workers=0, active_workers=0, placements_per_second=None, placements_percent=None,
                remaining_hours=None, errors=0)
    data.update(values)
    tmp = PROJECT / f'STATE-{os.getpid()}.tmp'
    tmp.write_text(json.dumps(data, indent=2) + '\n')
    os.replace(tmp, PROJECT / 'STATE.json')
    record(message)


def stop_check():
    if os.path.lexists(PROJECT / 'STOP'):
        raise StopRequested('Controller STOP is present. Completed units are preserved.')


def wait_gate_interval():
    deadline = time.monotonic() + 600
    while time.monotonic() < deadline:
        stop_check()
        time.sleep(max(0, min(5, deadline - time.monotonic())))


def owned_processes(home):
    found = []
    for p in Path('/proc').iterdir():
        if not p.name.isdecimal() or int(p.name) == os.getpid():
            continue
        try:
            cwd = (p / 'cwd').readlink()
            if cwd != home and home not in cwd.parents:
                continue
            args = [os.fsdecode(a) for a in (p / 'cmdline').read_bytes().split(b'\0') if a]
            names = {Path(a).name for a in args}
            if names & {'run_all.py', 'operator-s3p2.py', 'operator-s3p3.py'} or ('i8theta.py' in names and 'run' in args and 's3' in args):
                found.append(int(p.name))
        except (FileNotFoundError, ProcessLookupError, PermissionError):
            continue
    return sorted(found)


def require(condition, reason):
    if not condition:
        raise GateFailed(reason)


def verdict(summary, text):
    lines = [line.strip() for line in text.splitlines()]
    header = next((line for line in lines if line.startswith('shapes present:')), '')
    orientation = next((line for line in lines if line.startswith('ONE ORIENTATION ONLY:')), '')
    normalized = [' '.join(line.split()) for line in lines]
    signs = 'eps -1 signs +166 +256 +346 +355 +445 :'
    registered = [lines[i] for i, line in enumerate(normalized) if line.startswith(signs)]
    require((summary.get('prime'), summary.get('orientations'), summary.get('complete'), summary.get('package_version')) ==
            (67108837, [2], True, '1.1'), f'Second-prime readout metadata differs: {summary}')
    require(header == 'shapes present: 166, 256, 346, 355, 445; orientations [2]; hypotheses tested: 16; prime 67108837', f'Readout header: {header!r}')
    require(orientation.startswith('ONE ORIENTATION ONLY: read as A = +X[2]/4.'), f'Orientation formula: {orientation!r}')
    require(len(registered) == 1, f'Registered all-plus readout row absent or repeated. Rows found: {registered}. Passed hypotheses: {summary.get("passing_hypotheses")}.')
    expected = signs + ' PASS, conditions satisfied 32 of 32; c = 22413303, b^3 = -c = 44695534 (mod p)'
    require(' '.join(registered[0].split()) == expected, 'Different verdict on the registered row: ' + registered[0])
    require(isinstance(summary.get('passing_hypotheses'), int) and summary['passing_hypotheses'] >= 1, f'Readout JSON contradicts the passing text: {summary}')
    if summary['passing_hypotheses'] == 1:
        require((summary.get('signs'), summary.get('c')) == ({s: 1 for s in SHAPES}, 22413303), f'Unique-pass JSON contradicts the registered row: {summary}')
    return [header, orientation, registered[0], 'Readout JSON: ' + json.dumps(summary, sort_keys=True)]


def check_finished_p2(s):
    require((s.get('units_completed'), s.get('total_units'), s.get('errors')) == (TOTAL, TOTAL, 0), f'Second-prime status: {s}')
    folder = P2 / 'results'
    entries = {}
    for line in (folder / 'SHA256SUMS').read_text().splitlines():
        checksum, name = line.split('  ', 1)
        entries[name] = checksum
    for name in ('collect.txt', 'READOUT-67108837.json', 'readout.txt', 's3_result.json'):
        require(digest(folder / name) == entries.get(name), f'Publication integrity failed for {name}.')
    require(entries['s3_result.json'] == s.get('s3_result_sha256'), 'Published result digest differs from controller state.')
    collect = (folder / 'collect.txt').read_text().strip()
    require(bool(re.search(r'^s3: 6720 of 6720 units present; 967680 canonical placements;', collect, re.M)), f'Collection receipt: {collect!r}')
    summary = json.loads((folder / 'READOUT-67108837.json').read_text())
    return [f'P2 status=done, units_completed={TOTAL}, total_units={TOTAL}, errors=0.', collect,
            'Published files verified in work/s3-run-p2/results. s3_result.json SHA256 ' + entries['s3_result.json'],
            *verdict(summary, (folder / 'readout.txt').read_text())]


def gate():
    while True:
        stop_check()
        s = json.loads((P2 / 'STATE.json').read_text())
        status = s.get('status')
        jobs = owned_processes(P2_HOME)
        if status == 'done':
            try:
                evidence = check_finished_p2(s)
            except (OSError, KeyError, ValueError) as exc:
                raise GateFailed(f'Second-prime publication unavailable or invalid: {exc}') from exc
            if not jobs:
                stop_check()
                evidence.append('Controller STOP absent. Second-prime operator, launcher and workers exited; matching PIDs: [].')
                (BASE / 'GATE-P2.txt').write_text('\n'.join(evidence) + '\n')
                record('Gate passed. Archived collect/readout evidence follows.\n\n' + '\n'.join('    ' + line for line in evidence))
                return
        elif status not in ('running', 'collecting'):
            raise GateFailed(f'Second-prime run ended without successful publication: {status}. {s.get("progress")}')
        elif not jobs:
            stamp = datetime.fromisoformat(s['updated_utc'].replace('Z', '+00:00'))
            require((datetime.now(timezone.utc) - stamp).total_seconds() < 1800, 'Second-prime launcher and workers exited without completed publication and the heartbeat is stale.')
        update('waiting-for-p2', f'Gate pending. Second-prime status {status}, {s.get("units_completed")}/{TOTAL} units, {s.get("errors")} errors; matching PIDs {jobs}. Third-prime workers: 0.')
        wait_gate_interval()

def end_group(proc, production):
    if production and proc.poll() is None:
        proc.send_signal(signal.SIGINT)
        try:
            proc.wait(timeout=12)
        except subprocess.TimeoutExpired:
            pass
    for sig in (signal.SIGTERM, signal.SIGKILL):
        try:
            os.killpg(proc.pid, sig)
        except ProcessLookupError:
            break
        try:
            proc.wait(timeout=5)
        except subprocess.TimeoutExpired:
            pass
        if sig == signal.SIGTERM:
            time.sleep(0.5)
    proc.wait()


def child_workers(pid, previous):
    path = Path(f'/proc/{pid}/task/{pid}/children')
    try:
        ids = path.read_text().split()
    except FileNotFoundError:
        return set()
    live = set()
    for child in ids:
        p = Path('/proc') / child
        try:
            fields = (p / 'stat').read_text().rsplit(')', 1)[1].split()
            if fields[0] == 'Z':
                if child in previous and int(fields[49]):
                    raise RuntimeError(f'Worker {child} exited with status {os.waitstatus_to_exitcode(int(fields[49]))}.')
                continue
            args = (p / 'cmdline').read_bytes().split(b'\0')
        except (FileNotFoundError, ProcessLookupError):
            continue
        if b'run' in args and b's3' in args and os.fsencode(OUT) in args:
            live.add(child)
    return live


def scan_workers(offsets):
    for f in OUT.glob('worker_*.log'):
        with f.open('rb') as stream:
            stream.seek(offsets.get(f, 0))
            for raw in stream:
                line = raw.decode(errors='replace').strip()
                if ERROR.search(line):
                    raise RuntimeError(f'{f.name}: {line}')
            offsets[f] = stream.tell()


def execute(args, logname, cwd, status, production=False):
    args = [str(a) for a in args]
    stop_check()
    record(f'In {cwd}, ran {shlex.join(args)}. Output: {logname}.')
    logfile = BASE / logname
    with logfile.open('a' if production else 'w') as log, logfile.open() as reader:
        reader.seek(0, os.SEEK_END)
        proc = subprocess.Popen(args, cwd=cwd, stdout=log, stderr=subprocess.STDOUT, start_new_session=True)
        try:
            next_update = time.monotonic() + (10 if production else 590)
            seen, offsets = set(), {}
            rate = eta = percent = None
            first_rate = completed = False
            while True:
                stop_check()
                rc = proc.poll()
                if production:
                    for line in reader:
                        if ERROR.search(line):
                            raise RuntimeError(line.strip())
                        if line.startswith('ALL 6720 WORK UNITS ARE DONE'):
                            completed = True
                        m = RATE.search(line)
                        if m:
                            rate, percent = float(m[1]), float(m[2])
                            eta = float(m[3].split()[0]) if 'hours' in m[3] else None
                    scan_workers(offsets)
                if rc is not None:
                    if rc:
                        raise RuntimeError(f'{shlex.join(args)} exited {rc}. {logname}: ' + ' | '.join(logfile.read_text(errors='replace').splitlines()[-4:]))
                    if production and (not completed or len(unit_files()) != TOTAL):
                        raise RuntimeError(f'Incomplete production run. Completion marker={completed}; {len(unit_files())}/{TOTAL} units.')
                    break
                if production:
                    live = child_workers(proc.pid, seen)
                    if len(live) > 5 or (seen - live and len(unit_files()) < TOTAL - 5):
                        raise RuntimeError(f'Unexpected worker transition from {sorted(seen)} to {sorted(live)}.')
                    seen = live
                if time.monotonic() >= next_update or (production and rate is not None and not first_rate):
                    if production:
                        msg = f'{len(unit_files())}/{TOTAL} units saved; {len(seen)} active workers.'
                        if rate is not None:
                            msg += f' {rate:.2f} placements/s.'
                        if eta is not None:
                            msg += f' {eta:.1f} hours remaining.'
                        update(status, msg + ' Worker errors: 0.', workers=5, active_workers=len(seen),
                               placements_per_second=rate, placements_percent=percent, remaining_hours=eta)
                        first_rate = rate is not None
                    else:
                        update(status, f'{logname} is in progress.')
                    next_update = time.monotonic() + 590
                time.sleep(5 if production else 1)
        except BaseException:
            end_group(proc, production)
            raise


def prepare():
    global STEP
    STEP = 2
    update('verifying', 'Verifying the sealed staging inventory before copying the package.')
    inventory = SEALS / 'PREP-staging-2.sha256'
    if digest(inventory) != '752afc1d897119c04be2a067f797d9e9d805c0689c903dd87597e8ea99131b0f' or digest(SEALS / 'PREP-primes-2.md') != '1d02e506df33a7ed777c1c5551bb9a11a256cff6a977dd5f2f85d295af68be94':
        raise RuntimeError('Staging inventory or preparation report differs from its seal.')
    execute(['nice', '-n', '19', 'taskset', '-c', '0', 'sha256sum', '-c', inventory], 'STAGING-INTEGRITY.txt', STAGE, 'verifying')
    PACKAGE.mkdir(exist_ok=True)
    copied = {}
    for line in inventory.read_text().splitlines():
        checksum, name = line.split('  ', 1)
        if not name.startswith('package-v1.1/'):
            continue
        stop_check()
        dest = BASE / name
        if not dest.exists():
            shutil.copy2(STAGE / name, dest)
        if digest(dest) != checksum:
            raise RuntimeError(f'Ubuntu copy differs from the seal for {name}.')
        copied[dest.name] = checksum
    detector = 'detector_67108819.npz'
    golden = 'golden_67108819.json'
    if copied.get(detector) != '9cb86d9e5ace99899274820de4759fc702223573582a27ed52b2ee4e80275ff1' or copied.get(golden) != 'eda45106ca50bd13eb073fb26f83228fc194d756adfa4d09bedcef21b5e5bc1a':
        raise RuntimeError('Third-prime detector or golden differs from the calibration seal.')
    record(f'{len(copied)} sealed package files verified on the Ubuntu copy. {detector} {copied[detector]}; {golden} {copied[golden]}.')
    STEP = 3
    update('testing', 'Running the package self-test at prime 67108819.')
    execute(['python3', 'i8theta.py', 'selftest'], 'SELFTEST-67108819.txt', PACKAGE, 'testing')
    if (BASE / 'SELFTEST-67108819.txt').read_text().splitlines()[-1] != 'package version 1.1, prime 67108819; SELFTEST PASSED':
        raise RuntimeError('The expected third-prime self-test pass line is missing.')
    for name, checksum in copied.items():
        if digest(PACKAGE / name) != checksum:
            raise RuntimeError(f'Sealed file changed during the self-test: {name}.')
    record('package version 1.1, prime 67108819; SELFTEST PASSED. All copied sealed files verified again.')


def valid_config(data):
    return (data.get('mode'), data.get('prime'), data.get('orientations'), data.get('package_version')) == ('s3', PRIME, [2], '1.1')


def run():
    global STEP
    STEP = 6
    stop_check()
    if owned_processes(P2_HOME) or owned_processes(BASE):
        raise RuntimeError('A second-prime process or another third-prime launcher/worker is active.')
    receipt = BASE / 'owned-output.txt'
    if not receipt.exists():
        if OUT.exists():
            raise RuntimeError('Unclaimed third-prime output directory already exists.')
        with receipt.open('x') as file:
            file.write(str(OUT) + '\n')
    if receipt.read_text().strip() != str(OUT):
        raise RuntimeError('Output ownership receipt does not match the absolute directory.')
    OUT.mkdir(exist_ok=True)
    metadata = OUT / 'RUN-INFO.json'
    if metadata.exists() or unit_files():
        if not valid_config(json.loads(metadata.read_text())):
            raise RuntimeError('Existing work units have incompatible run information.')
    if os.getpriority(os.PRIO_PROCESS, 0) != 0 or os.sched_getscheduler(0) != os.SCHED_OTHER:
        raise RuntimeError('Launcher priority differs from the second run (SCHED_OTHER, nice 0).')
    update('running', f'Starting prime 67108819 in {OUT}, orientation 2, five workers, nice 0, SCHED_OTHER. Thread limits {THREADS}.', workers=5)
    execute(['python3', 'run_all.py', '--orientations', '2', '--workers', '5', '--out', OUT], 'RUN-OUTPUT.log', PACKAGE, 'running', True)

def publish(src, destname):
    stop_check()
    temp = PROJECT / (destname + '.partial')
    target = PROJECT / destname
    checksum = digest(src)
    shutil.copyfile(src, temp)
    if digest(temp) != checksum:
        raise RuntimeError(f'Published copy differs for {destname}.')
    stop_check()
    os.replace(temp, target)
    return checksum


def collect():
    global STEP
    STEP = 7
    update('collecting', 'All 6720 units saved. Collecting all raw per-shape arrays and reading out prime 67108819.')
    execute(['python3', 'i8theta.py', 'collect', 's3', OUT], 'COLLECT-67108819.txt', PACKAGE, 'collecting')
    raw = OUT / 's3_result.json'
    result = json.loads(raw.read_text())
    receipt = (BASE / 'COLLECT-67108819.txt').read_text().strip()
    if not valid_config(result) or result.get('complete') is not True or '6720 of 6720 units present; 967680 canonical placements;' not in receipt:
        raise RuntimeError('Third-prime collect failed coverage or configuration: ' + receipt)
    arrays = result.get('per_shape', {})
    if set(arrays) != set(SHAPES) or any(len(pair) != 2 or any(len(row) != 262 for row in pair) for pair in arrays.values()):
        raise RuntimeError('Raw result does not contain the five full 2 by 262 per_shape arrays.')
    record(receipt + ' Five complete raw arrays verified.')
    summary = BASE / 'READOUT-67108819.json'
    execute(['python3', 'readout.py', raw, '--json', summary], 'READOUT-67108819.txt', PACKAGE, 'collecting')
    readout = json.loads(summary.read_text())
    if (readout.get('complete'), readout.get('prime'), readout.get('orientations'), readout.get('package_version')) != (True, PRIME, [2], '1.1'):
        raise RuntimeError('Third-prime readout provenance differs from the collection.')
    names = ['operator-s3p3.py', 'GATE-P2.txt', 'STAGING-INTEGRITY.txt', 'SELFTEST-67108819.txt',
             'RUN-OUTPUT.log', 'COLLECT-67108819.txt', 'READOUT-67108819.txt', summary.name]
    units = sorted(unit_files())
    if len(units) != TOTAL:
        raise RuntimeError(f'Archive has {len(units)} completed unit files.')
    expected = {f'{OUT.name}/{p.name}': digest(p) for p in [*units, raw, OUT / 'RUN-INFO.json', *sorted(OUT.glob('worker_*.log'))]}
    inside = OUT / 'SHA256SUMS'
    inside.write_text(''.join(f'{h}  {Path(name).name}\n' for name, h in sorted(expected.items())))
    expected[f'{OUT.name}/SHA256SUMS'] = digest(inside)
    expected.update({name: digest(BASE / name) for name in names})
    archive = BASE / 'S3-67108819-o2.tar.gz'
    temp = BASE / 'S3-67108819-o2.tar.gz.partial'
    execute(['tar', '-czf', temp, OUT.name, *names], 'ARCHIVE-67108819.txt', BASE, 'collecting')
    seen = set()
    with tarfile.open(temp, 'r|gz') as stream:
        for i, item in enumerate(stream):
            if i % 100 == 0:
                stop_check()
            if item.name in expected:
                with stream.extractfile(item) as file:
                    actual = hashlib.sha256(file.read()).hexdigest()
                if actual != expected[item.name]:
                    raise RuntimeError('Archive member differs: ' + item.name)
                seen.add(item.name)
    if seen != set(expected):
        raise RuntimeError('Archive is missing one or more collection files.')
    os.replace(temp, archive)
    products = [(archive, archive.name), (raw, 's3_result_67108819.json'), (OUT / 'RUN-INFO.json', 'RUN-INFO-67108819.json'),
                (BASE / 'COLLECT-67108819.txt', 'COLLECT-67108819.txt'), (summary, summary.name),
                (BASE / 'READOUT-67108819.txt', 'READOUT-67108819.txt')]
    hashes = {name: publish(src, name) for src, name in products}
    manifest = BASE / 'SHA256SUMS-67108819'
    manifest.write_text(''.join(f'{h}  {name}\n' for name, h in hashes.items()))
    publish(manifest, manifest.name)
    stop_check()
    h = hashes['s3_result_67108819.json']
    ah = hashes[archive.name]
    update('done', f'67108819: 6720/6720 units, 0 worker errors. Raw s3_result.json SHA256 {h}. Collection archive {archive.name}, SHA256 {ah}.',
           s3_result_sha256=h, archive=archive.name, archive_sha256=ah)


def on_signal(signum, frame):
    raise StopRequested(f'Operator received signal {signum}. Completed units are preserved.')


def main():
    if Path(__file__).resolve().parent != BASE:
        raise SystemExit('Run the Ubuntu copy in ' + str(BASE))
    os.chdir(BASE)
    os.environ.update(THREADS, I8_PRIME=str(PRIME), PYTHONUNBUFFERED='1', PYTHONDONTWRITEBYTECODE='1', TMPDIR=str(BASE / 'tmp'))
    signal.signal(signal.SIGTERM, on_signal)
    signal.signal(signal.SIGHUP, on_signal)
    with (BASE / 'launcher.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        previous = json.loads((PROJECT / 'STATE.json').read_text())
        if previous.get('status') in ('done', 'gate-failed'):
            raise SystemExit('Closed controller state: ' + previous['status'])
        try:
            stop_check()
            gate()
            prepare()
            run()
            collect()
        except (StopRequested, KeyboardInterrupt) as exc:
            update('stopped', str(exc) or 'Interrupted. Completed units are preserved.')
        except GateFailed as exc:
            update('gate-failed', 'Third-prime gate failed. ' + str(exc))
        except Exception as exc:
            update('error', f'Stopped at step {STEP}: {type(exc).__name__}: {exc}', errors=1)
            raise


if __name__ == '__main__':
    main()
