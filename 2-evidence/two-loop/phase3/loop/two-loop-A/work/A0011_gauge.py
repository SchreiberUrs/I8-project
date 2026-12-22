"""An exact sparse symplectic complement for the six-wave frame.
Use track B's isotropic-pivot reduction with A's Taylor algebra. A pair
of residual Darboux coordinates is attached to each untouched little
block. Choosing constant pivots first avoids geometric-series fill."""
from A0010_Qcompact import W,R,controls,init,shortlist
from A0010_Qgeom import Exact
from A0010_collision import Extended
from types import FunctionType
from contextlib import contextmanager
import sys
b=W.parents[1]/'two-loop-B/work'
sys.path.append(str(b))
import B6_simple_gauge as B
def rebind(f,ns):return FunctionType(f.__code__,ns,f.__name__,f.__defaults__,f.__closure__)
def build():
    ns=dict(B.dar.__globals__,J=R,standard=Exact.dar)
    ns['eliminate']=rebind(B.eliminate,ns)
    return rebind(B.dar,ns)
@contextmanager
def simple():
    old=Exact.dar
    Exact.dar=staticmethod(build())
    try:yield
    finally:Exact.dar=staticmethod(old)
def profile(j,th,i):
    from A0010_collision import geometry,direction
    d=direction(j,th);stats=[]
    from contextlib import nullcontext
    for ctx in (nullcontext(),simple()):
        with ctx:
            L,B0,r,p,s,ex=geometry(j,i,th,d)
            data=[R.const(v).v for v in B0.flat]
            stats.append(dict(nonzero_coefficients=sum(bool(x) for v in data for x in v),
                         max_bits=max(max(abs(int(x.numerator)).bit_length(),int(x.denominator).bit_length()) for v in data for x in v)))
    return stats
if __name__=='__main__':
    import json
    print(json.dumps(profile(*map(int,sys.argv[1:])),indent=2))
