"""Read-only cross-track replay of the global nonzero lower-variation witness."""
import sys,json
from pathlib import Path
from fractions import Fraction
HERE=Path(__file__).resolve().parent
TRACK=HERE.parent
OTHER=TRACK.parent/'two-loop-A'/'work'
sys.dont_write_bytecode=True
def readonly(event,args):
    if event=='open' and isinstance(args[0],str) and (isinstance(args[1],str) and any(x in args[1] for x in 'wax+') or isinstance(args[2],int) and args[2]&3):
        p=Path(args[0]).resolve()
        if not p.is_relative_to(TRACK):raise PermissionError(f'cross-track write refused: {p}')
sys.addaudithook(readonly)
sys.path.insert(0,str(OTHER))
from A0010_rank_one import main as rank
from A0010_graviton_soft import main as soft
from A0010_graviton_lower import main as lower
from A0010_cubic_check import main as cubic
from A0010_graviton_wall import trial
from itertools import combinations
def run():
    conv=lambda x:json.loads(json.dumps(x))
    for name,fn in [('graviton-lower',lower),('graviton-soft',soft),('cubic-check',cubic),('rank-one',rank)]:
        got=conv(fn());receipt=json.loads((OTHER/f'A0010-{name}.json').read_bytes())
        assert got==receipt,(name,got,receipt)
        print('matched A0010-'+name,flush=True)
    tests=conv([trial(i,j,Fraction(s)) for i,j in combinations(range(3),2) for s in (2,3)])
    assert tests==json.loads((OTHER/'A0010-graviton-wall.json').read_bytes())['tests']
    print('global lower witness h1: -1512; 6 hard contour controls; lower-choice rank 1',flush=True)
if __name__=='__main__':run()

