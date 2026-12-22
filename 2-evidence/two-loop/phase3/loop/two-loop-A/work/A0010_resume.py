"""Handle temporary Windows file-sharing conflicts on Dropbox checkpoints.
Numerical checkpoint signatures are validated by the unmodified driver."""
from pathlib import Path
import time,sys,os
from A0006_benchmark import controls
import A0010_flags as flags
replace=os.replace
def robust(a,b):
    for _ in range(8):
        try:return replace(a,b)
        except PermissionError:time.sleep(.25)
    # Retain the complete staged copy across the ordinary file-write fallback.
    data=Path(a).read_bytes()
    for _ in range(20):
        controls()
        try:
            with open(b,'wb') as out:out.write(data);out.flush();os.fsync(out.fileno())
            return
        except PermissionError:time.sleep(.5)
    raise PermissionError('checkpoint remains locked')
if __name__=='__main__':
    os.replace=robust
    flags.run(int(sys.argv[1]),list(map(int,sys.argv[2:])) or [3,6,5,4])

