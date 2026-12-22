"""Short-lived compiler and replay directories inside the track, inheriting its Windows access entries."""
from contextlib import contextmanager
from pathlib import Path
import time
from uuid import uuid4

WORK=Path(__file__).resolve().parent


@contextmanager
def scratch(prefix):
    if prefix not in ('check-hard-','check-pauli-','check-reads-','check-native-'):
        raise ValueError(prefix)
    root=WORK/(prefix+uuid4().hex)
    root.mkdir()
    try:
        yield root
    finally:
        assert root.resolve().parent==WORK and root.name.startswith(prefix)
        for attempt in range(12):
            try:
                for item in root.iterdir():
                    if item.is_symlink() or not item.is_file():raise RuntimeError(item)
                    item.unlink()
                root.rmdir()
                break
            except PermissionError:
                if attempt==11:raise
                time.sleep(1)
