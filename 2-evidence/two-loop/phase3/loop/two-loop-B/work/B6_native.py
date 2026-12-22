"""Bind A's checked convolution kernel to the active finite monomial ideal."""
from pathlib import Path
from hashlib import sha256
import json
W=Path(__file__).parent;A=W.parents[1]/'two-loop-A'/'work'
def freeze():
    receipt={}
    for name in ('A0010_native.py','A0010_jetllvm.dll','A0010_jetring.ll'):
        src=A/name;dest=W/name
        if not dest.exists():dest.write_bytes(src.read_bytes())
        receipt[name]={'sha256':sha256(dest.read_bytes()).hexdigest(),'original':str(src)}
    out=W/'B6-A-native.json'
    if out.exists():assert json.loads(out.read_bytes())==receipt
    else:out.write_text(json.dumps(receipt,indent=2)+'\n')
def enable():
    freeze()
    import A0010_native as N
    import A0010_modjet as F
    import numpy as np
    anchor=None;arrays=None
    def active(_):
        nonlocal anchor,arrays
        if anchor is not F.A:
            s=np.r_[F.ptr,len(F.A)]
            assert len(F.A)<2**31 and int(np.diff(s).max())*(F.P-1)**2<2**63
            arrays=tuple(np.ascontiguousarray(v,dtype=np.int32) for v in (s,F.A,F.B));anchor=F.A
        return arrays
    N.sparse=active;N.enable()
if __name__=='__main__':
    enable()
    from B6_ordered_jet import F,layout,check
    from A0010_native import dense,old
    import numpy as np
    assert check()[1]>=0
    layout(2,[3,6,5],[3,5,6],(2,0,1),(0,0,1))
    rng=np.random.default_rng(3321)
    a,b=[rng.integers(-F.P,F.P,size=(F.N,*shape)) for shape in ((1,5),(4,5))]
    assert np.array_equal(dense(a,b),old(a,b))
    print('validated active nonrectangular support',F.N,len(F.A))
