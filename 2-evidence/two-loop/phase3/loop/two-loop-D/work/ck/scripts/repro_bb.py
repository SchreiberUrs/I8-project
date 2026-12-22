"""Track D, INSTR-D-0008: reproduce C's logged {b0,b1} r^1 result (C0005-bb.json) with the copied engine (unchanged)."""
import json, sys, os
sys.path.insert(0, os.getcwd())
import importlib.util
spec = importlib.util.spec_from_file_location('C0005_bb', os.path.join(os.getcwd(), 'C0005_bb.py'))
m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
out = {s: m.check(s) for s in (1, 2, 3)}
ref = json.load(open('C0005-bb.json'))
same = all(json.loads(json.dumps(out[s])) == ref[str(s)] for s in (1, 2, 3))
print('reproduces C0005-bb.json (seeds 1-3, r^1 data):', same)
