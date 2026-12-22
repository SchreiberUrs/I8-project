"""Turn a non-unit spin-frame denominator into a chart rejection.
The physical cut is computed only on a common regular chart. The guard
preserves the arithmetic on every unit and leaves all Ward checks active."""
import sys,runpy
from pathlib import Path
import A0010_modjet as F
original_inverse=F.Q.inv
def inverse(x):
    if not int(x.v[0]):
        raise ZeroDivisionError('spin frame denominator is not a unit')
    return original_inverse(x)
def install():
    F.Q.inv=inverse
if __name__=='__main__':
    install()
    root=Path(__file__).resolve().parent
    allowed={'A0010_matrix.py','A0010_gxexchange.py','A0010_contourcheck.py','A0010_topGX.py'}
    program=sys.argv[1]
    if program not in allowed:raise ValueError(program)
    sys.argv=[str(root/program),*sys.argv[2:]]
    runpy.run_path(sys.argv[0],run_name='__main__')

