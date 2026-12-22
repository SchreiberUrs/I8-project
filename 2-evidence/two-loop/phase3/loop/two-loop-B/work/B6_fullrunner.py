"""Run the complete lower space with all raw Fock sectors and a common contour shift."""
from B6_extended import *
from B6_fulltensor import evaluate as complete
import B6_allsextic as full
full.evaluate=complete
# Bind the full tensor implementation into the digest checked by the runner.
import B6_extended as driver
real_hash=driver.sha256
def bound_hash(b):
    return real_hash(b+(W/'B6_fulltensor.py').read_bytes()+(W/'B6_fullrunner.py').read_bytes())
driver.sha256=bound_hash
if __name__=='__main__':run(int(sys.argv[1]),'full',list(map(int,sys.argv[2:])) or [3,6,4,5])

