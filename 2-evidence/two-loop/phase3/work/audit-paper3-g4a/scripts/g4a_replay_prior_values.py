"""G4a audit: read-only replay of track B's value-only prior four-span rotation ranks (B11_value_rank prior).
Runs B's own B5_fourspan_mixed.run(label, N, 0, 'verify') in place; writes nothing outside this audit folder.
Run with: PYTHONDONTWRITEBYTECODE=1 python3 -B g4a_replay_prior_values.py <I8-workspace root> <label e.g. 110> <N> <out.json>
"""
import sys, os, json, time, importlib.util, contextlib, io
from pathlib import Path
ROOT = Path(sys.argv[1]); lab = sys.argv[2]; N = int(sys.argv[3]); OUT = Path(sys.argv[4])
W = ROOT / 'loop/two-loop-B/work'
ARCH = ROOT / 'vendor/Codex/2026-11-08/continue-the-i8-deformation-proof-project/work'
AUD = ROOT / 'work/note9-check/scripts'
patched = W / 'B11-runtime/B5_sixplane_11_sizes.py'
assert patched.is_file()
os.environ['N9_ARCH'] = str(ARCH); os.environ['N9_BWORK'] = str(W)
sys.path[:0] = [str(patched.parent), str(ARCH), str(AUD), str(W)]
spec = importlib.util.spec_from_file_location('B5_sixplane_11_sizes', patched)
mod = importlib.util.module_from_spec(spec); sys.modules[spec.name] = mod; spec.loader.exec_module(mod)
t = time.time()
buf = io.StringIO()
with contextlib.redirect_stdout(buf):
    import B5_fourspan_mixed as M
    k = M.run(tuple(map(int, lab)), N, 0, 'verify')
res = dict(label=lab, N=N, rank=k, seconds=round(time.time() - t, 1), log=buf.getvalue()[-500:])
OUT.write_text(json.dumps(res, indent=1)); print(json.dumps(res))
