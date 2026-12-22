"""G4a audit: read-only replay of track B's scalar (38) and later-block (672) four-span rotation ranks.
Usage: PYTHONDONTWRITEBYTECODE=1 python3 -B g4a_replay_scalar_later.py <root> scalar|later <out.json>
"""
import sys, os, json, time, importlib.util, contextlib, io
from pathlib import Path
ROOT = Path(sys.argv[1]); which = sys.argv[2]; OUT = Path(sys.argv[3])
W = ROOT / 'loop/two-loop-B/work'
ARCH = ROOT / 'vendor/Codex/2026-11-08/continue-the-i8-deformation-proof-project/work'
AUD = ROOT / 'work/note9-check/scripts'
patched = W / 'B11-runtime/B5_sixplane_11_sizes.py'
os.environ['N9_ARCH'] = str(ARCH); os.environ['N9_BWORK'] = str(W)
sys.path[:0] = [str(patched.parent), str(ARCH), str(AUD), str(W)]
spec = importlib.util.spec_from_file_location('B5_sixplane_11_sizes', patched)
mod = importlib.util.module_from_spec(spec); sys.modules[spec.name] = mod; spec.loader.exec_module(mod)
t = time.time(); buf = io.StringIO()
with contextlib.redirect_stdout(buf):
    if which == 'scalar':
        import B5_fourspan_scalar as S; k = S.main()
    else:
        import B5_fourspan_cluster_five as C; k = C.main(15, 0, 1)
res = dict(block=which, rank=k, seconds=round(time.time() - t, 1), log=buf.getvalue()[-800:])
OUT.write_text(json.dumps(res, indent=1)); print(json.dumps(res))
