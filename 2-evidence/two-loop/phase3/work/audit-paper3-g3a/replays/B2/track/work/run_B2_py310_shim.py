"""Audit runner: Python 3.10 lacks hashlib.file_digest (3.11+). This shim adds an
equivalent function, then runs the (path-patched) copy of replay_B2.py unchanged."""
import hashlib, runpy, sys, os
def _file_digest(f, name):
    h = hashlib.new(name)
    for chunk in iter(lambda: f.read(1 << 20), b''):
        h.update(chunk)
    return h
if not hasattr(hashlib, 'file_digest'):
    hashlib.file_digest = _file_digest
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, here)
sys.argv = [os.path.join(here, 'replay_B2_audit.py')] + sys.argv[1:]
runpy.run_path(sys.argv[0], run_name='__main__')
