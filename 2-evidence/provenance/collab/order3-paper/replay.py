"""Replay the published packets in scratch, then check the plane control and paper inputs."""
import hashlib
import json
import subprocess
import sys
import shutil
import tempfile
import time
from uuid import uuid4
import zipfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
COLLAB = HERE.parent
CERT = COLLAB / "certificates"


def extract(path, dest):
    with zipfile.ZipFile(path) as archive:
        for item in archive.infolist():
            if not (dest / item.filename).resolve().is_relative_to(dest):
                raise ValueError(item.filename)
        archive.extractall(dest)


def run(script, *args):
    subprocess.run([sys.executable, "-B", str(script), *map(str, args)],
                   cwd=script.parent, check=True)


def replay_upper_lemma(root):
    mirror = root / "collab"
    for directory in ("certificates/order3-H6", "certificates/nine-leg-reference"):
        shutil.copytree(COLLAB / directory, mirror / directory)
    for name in ("certificates/order3-centered-separation/order3-centered-separation.zip",
                 "certificates/order3-diagnostics/D2-audit.zip",
                 "certificates/order3-diagnostics/D4-audit.zip",
                 "order2/replays/order3-separation-independent.zip"):
        target = mirror / name
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(COLLAB / name, target)
    for script in ("anatomy", "global_bound", "marked_bound", "plane_zero", "saturation"):
        run(mirror / "certificates/order3-H6" / (script + ".py"))


def main():
    manifest = HERE / "SHA256SUMS"
    if manifest.exists():
        for line in manifest.read_text(encoding="utf-8-sig").splitlines():
            expected, name = line.split("  ", 1)
            path = HERE / name
            with path.open("rb") as stream:
                digest = hashlib.file_digest(stream, "sha256").hexdigest()
            assert digest == expected, name
    if "--hash-only" in sys.argv:
        assert manifest.is_file()
        return
    root = Path(tempfile.gettempdir()).resolve() / ("order3-replay-" + uuid4().hex)
    root.mkdir(mode=0o755)
    try:
        for name, packet in [
            ("separation", "order3-centered-separation/order3-centered-separation.zip"),
            ("d2", "order3-diagnostics/D2-audit.zip"),
            ("d5", "order3-diagnostics/D5-audit.zip"),
            ("d8", "order3-diagnostics/ordinary-transfer/D8-ordinary-soft.zip"),
            ("d9", "order3-diagnostics/ordinary-transfer/D9-ordinary-ten-wave.zip"),
        ]:
            extract(CERT / packet, root / name)
        run(root / "d5" / "d5_verify.py")
        run(root / "d8" / "verify_d8.py")
        run(root / "d9" / "verify_d9.py")
        run(root / "d2" / "verify_d2.py", root / "separation", CERT / "nine-leg-reference")
        replay_upper_lemma(root)
    finally:
        for attempt in range(12):
            try:
                shutil.rmtree(root)
                break
            except PermissionError:
                if attempt == 11:
                    raise
                time.sleep(0.5)
    run(CERT / "nine-leg-reference" / "verify_short.py")
    from plane_control import control
    expected = json.loads((HERE / "plane-control.json").read_text(encoding="utf-8-sig"))
    assert json.loads(json.dumps(control())) == expected
    print("Verified plane control, including the perturbed upper coefficient.")


if __name__ == "__main__":
    main()
