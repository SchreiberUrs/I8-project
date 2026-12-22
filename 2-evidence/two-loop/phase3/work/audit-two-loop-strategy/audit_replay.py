"""Offline replay. Run python -B audit_replay.py in this directory.

--record writes the initial SHA-256 inventory and run receipt in this directory.
Default verifies pinned inputs and reruns every check, one worker at a time.
Only the one-time pin_literature.py fetch needs the network. Python 3.12 and
NumPy are used. The independent checks use the standard library. The optional
from-scratch generation of higher contact roots additionally needs python-flint.
"""
from contextlib import redirect_stdout
from datetime import datetime, timezone
from hashlib import sha256
from importlib.metadata import version
from io import StringIO
import gzip
from pathlib import Path
import argparse
import json
import os
import platform
import re
import runpy
import subprocess
import sys
import time

HERE = Path(__file__).resolve().parent
BASE = HERE.parents[2]
WORK = HERE.parents[1]
MEMO = HERE.parent/"two-loop-strategy"
RELEASE = BASE/"I8"
LOOP = WORK/"loop"
SUMS = HERE/"input-hashes.sha256"
RECEIPT = HERE/"audit-receipt.json"
JOBS = [HERE/s for s in ("audit_extreme.py","audit_periods.py","audit_evidence.py",
                         "audit_kinematics.py","audit_ramond.py","audit_plane_contact.py","audit_plane_span.py","audit_higher_fill.py")]
JOBS += [MEMO/(name+".py") for name in (
    "verify_strategy","verify_higher_row","verify_extreme_stationary","verify_finite_bv_bounds",
    "verify_detector_support","verify_gram_boost","verify_schwinger_ward","verify_source_transfer",
    "verify_circle_flags","verify_six_wave_lift","verify_seven_scalar_gradient","verify_rank_four_identity")]
JOBS += [RELEASE/"2-evidence/two-loop/gateA/REPLAY-GATE-A2.py"]


def rel(p):
    return Path(p).resolve().relative_to(BASE).as_posix()


def digest(path):
    with path.open("rb") as stream:
        return sha256_stream(stream)


def sha256_stream(stream):
    from hashlib import file_digest
    return file_digest(stream, "sha256").hexdigest()


def text_inputs():
    yield HERE/"BRIEF-audit-two-loop-strategy.md"
    yield HERE/"audit_replay.py"
    yield HERE/"pin_literature.py"
    yield HERE/"STEERING-input.md"
    yield HERE/"audit_higher_contacts.py"
    roots = HERE/"audit-higher-roots.json"
    yield roots
    for name,h in json.loads(roots.read_bytes())["input_sha256"].items():
        path = BASE/name
        if digest(path) != h:
            raise ValueError(f"Rational contact input changed: {name}")
        yield path
    plane = HERE/"audit-plane-span.json.gz"
    yield plane
    for name,h in json.loads(gzip.decompress(plane.read_bytes()))["input_sha256"].items():
        path = BASE/name
        if digest(path) != h:
            raise ValueError(f"Plane boundary input changed: {name}")
        yield path
    yield from sorted((HERE/"literature").glob("*.pdf"))
    for name in ("TWO-LOOP-STRATEGY.md","TWO-LOOP-PROOFS.md","handoffs/20261119T0544Z-eight-hours.md"):
        yield MEMO/name
    for name in ("two-loop-A/outbox/REPORT-A-0004.md","two-loop-A/outbox/REPORT-A-0005.md",
                 "two-loop-A/outbox/REPORT-A-0008.md","two-loop-A/outbox/REPORT-A-0011.md",
                 "two-loop-B/outbox/REPORT-B-0002.md","two-loop-B/outbox/REPORT-B-0005.md",
                 "two-loop-B/outbox/REPORT-B-0008.md","two-loop-B/outbox/NOTE-B-0009-1.md",
                 "two-loop-B/outbox/NOTE-B-0009-2.md","two-loop-B/outbox/NOTE-B-0009-3.md",
                 "two-loop-B/outbox/NOTE-B-0009-4.md","two-loop-B/outbox/NOTE-B-0009-5.md",
                 "two-loop-B/outbox/NOTE-B-0009-6.md","two-loop-B/outbox/NOTE-B-0009-7.md",
                 "two-loop-B/work/B9-primitive-incidence.json","two-loop-B/work/B9_trace_all.py",
                 "two-loop-B/work/B9_weighted_fixed.py","two-loop-B/work/B9_weighted_contact.py",
                 "two-loop-A/outbox/NOTE-A-0012-7.md","two-loop-A/outbox/NOTE-A-0012-8.md",
                 "two-loop-A/outbox/NOTE-A-0012-9.md","two-loop-A/outbox/NOTE-A-0012-10.md",
                 "two-loop-A/work/A0012_quartic_period.py",
                 "two-loop-B/work/B9_plane_contact.py","two-loop-B/work/B9_contact_replay.py",
                 "two-loop-B/work/B9-rank4-normal.json","two-loop-B/work/B8-manifest.json",
                 "two-loop-A/outbox/NOTE-A-0011-8.md","two-loop-A/outbox/NOTE-A-0011-17.md",
                 "two-loop-B/outbox/NOTE-B-0007-13.md","two-loop-A/work/A0004-double-box.json",
                 "two-loop-A/work/A0005-cut-to-pole.json","two-loop-A/work/A0012-gaussian-boxes.json",
                 "two-loop-A/work/A0010_residual.py","two-loop-A/work/A0010_collision.py","two-loop-A/work/A0011_minB.py"):
        yield LOOP/name
    for name in ("2-evidence/CLAIMS.yaml","1-papers/I8-project-overview.pdf","1-papers/I8-order-three-paper.pdf",
                 "1-papers/src/overview/main.tex","1-papers/src/order-two/appendices/conservation.tex",
                 "1-papers/src/order-two/appendices/classical.tex","1-papers/src/order-two/appendices/superspace-theorem.tex",
                 "1-papers/src/order-three/component.tex","1-papers/src/order-three/symbol.tex",
                 "1-papers/src/order-three/sewing.tex","1-papers/src/order-three/classification.tex",
                 "2-evidence/two-loop/chi9/CHI9.md","2-evidence/two-loop/TWO-LOOP-STAGE1.md",
                 "2-evidence/two-loop/gateA/GATE-A2.md"):
        yield RELEASE/name


def worker(path):
    if path not in JOBS:
        raise ValueError(path)
    observed = {path}
    write_flags = os.O_WRONLY | os.O_RDWR | os.O_APPEND | os.O_CREAT | os.O_TRUNC

    def trace(event, args):
        if event != "open":
            return
        name, mode, flags = args
        if flags & write_flags:
            raise PermissionError(f"Audit workers are read-only: {name}")
        if not isinstance(name, (str, bytes)):
            return
        p = Path(os.fsdecode(name))
        if not p.is_absolute():
            p = Path.cwd()/p
        if p.is_relative_to(BASE) and p.suffix != ".pyc" and p.is_file():
            observed.add(p.resolve())

    sys.dont_write_bytecode = True
    sys.addaudithook(trace)
    sys.path.insert(0,str(path.parent))
    sys.argv = [str(path)]
    buf = StringIO()
    start = time.process_time()
    with redirect_stdout(buf):
        if path.name == "REPLAY-GATE-A2.py":
            # The release uses a launch-directory-relative archive name. Resolve that
            # same input without changing the audit process working directory.
            scope = runpy.run_path(str(path),run_name="audit_release_gate")
            entry = scope["main"]
            entry.__globals__["PUBLIC"] = BASE/scope["PUBLIC"]
            entry()
        else:
            runpy.run_path(str(path),run_name="__main__")
    for mod in list(sys.modules.values()):
        if getattr(mod,"__file__",None):
            p = Path(mod.__file__).resolve()
            if p.is_relative_to(BASE) and p.suffix == ".py" and p.is_file():
                observed.add(p)
    print(json.dumps({"name":path.name, "cpu_seconds":round(time.process_time()-start,3),
                      "stdout":buf.getvalue().strip(),"files":sorted(map(rel,observed))}))


def check_value(run):
    out = run["stdout"]
    if run["name"].startswith("audit_") or run["name"] == "REPLAY-GATE-A2.py":
        return json.loads(out)
    if run["name"] == "verify_rank_four_identity.py":
        # The upstream interpolation prints wall time on its last output line.
        out = re.sub(r"(?m)(exact Ward identity on all interpolating rows; seconds) [\d.]+$",r"\1 [elapsed]",out)
    return out


def run(record):
    old = {}
    if not record:
        for line in SUMS.read_text(encoding="utf-8-sig").splitlines():
            h,name = line.split("  ",1)
            old[name] = h
        for name,h in old.items():
            path = BASE/name
            if not path.is_file() or digest(path) != h:
                raise ValueError(f"Pinned input has changed: {name}")
        print(f"Verified {len(old)} input hashes",flush=True)
    started = datetime.now(timezone.utc).isoformat()
    names = {rel(p) for p in text_inputs()}
    initial = {name:digest(BASE/name) for name in names}
    results = []
    env = os.environ | {k:"1" for k in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS",
                                        "NUMEXPR_NUM_THREADS","VECLIB_MAXIMUM_THREADS","BLIS_NUM_THREADS")}
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    for script in JOBS:
        cmd = [sys.executable,"-B","-X","utf8",str(Path(__file__).resolve()),"--worker",rel(script)]
        result = subprocess.run(cmd,cwd=HERE,env=env,capture_output=True,encoding="utf-8")
        if result.returncode:
            raise RuntimeError(f"{script.name} failed\n{result.stdout}\n{result.stderr}")
        run = json.loads(result.stdout)
        names.update(run["files"])
        results.append(run)
        print(f"PASS {script.name} ({run['cpu_seconds']} CPU-s)",flush=True)
    hashes = {name:digest(BASE/name) for name in sorted(names)}
    if any(hashes[name] != h for name,h in initial.items()):
        raise ValueError("A source changed during the run")
    if record:
        data = {"start_utc":started,"end_utc":datetime.now(timezone.utc).isoformat(),
                "python":platform.python_version(),"python_executable_sha256":digest(Path(sys.executable)),
                "platform":platform.platform(),"numpy":version("numpy"),
                "single_worker":True,"worker_writes":False,
                "input_hash_algorithm":"SHA-256","relative_to":str(BASE),"hash_count":len(hashes),
                "checks":results}
        SUMS.write_text("".join(f"{h}  {name}\n" for name,h in hashes.items()),encoding="utf-8")
        RECEIPT.write_text(json.dumps(data,indent=2,ensure_ascii=True)+"\n",encoding="utf-8")
    else:
        assert hashes == old, "An unpinned input entered the replay"
        cached = json.loads(RECEIPT.read_bytes())
        baseline = {r["name"]: r for r in cached["checks"]}
        assert set(baseline) == {r["name"] for r in results}
        for r in results:
            previous = baseline[r["name"]]
            assert r["files"] == previous["files"], r["name"]
            assert check_value(r) == check_value(previous), r["name"]
    print(f"Completed {len(results)} checks. {len(hashes)} pinned inputs.",flush=True)


if __name__ == "__main__":
    args = argparse.ArgumentParser()
    args.add_argument("--record",action="store_true")
    args.add_argument("--worker")
    opt = args.parse_args()
    if opt.worker:
        worker((BASE/opt.worker).resolve())
    else:
        run(opt.record)
