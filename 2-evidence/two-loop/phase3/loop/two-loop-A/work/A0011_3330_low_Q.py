"""Characteristic-zero replay of the higher 3330 positive-graviton contour.
All eight homogeneous columns and the polynomial GX contribution use the
integer Bose orbit. The separate GX exchange is not included here."""
import A0011_3330_low_normal as mod
from A0011_velocity_source import make,projector
from A0011_velocity_native import one
from A0011_low_mhv import frames
from A0011_higher_blocks import read,red
from B6_Q_pole import exterior,smul
from B6_exact_pull import X,J
from B6_Q_volumes import features
from fractions import Fraction as Q
from flint import fmpq
from itertools import combinations
from contextlib import redirect_stdout
from io import StringIO
from functools import cache
from pathlib import Path
import numpy as np,json
W=mod.W;controls=mod.controls;digest=mod.digest
src=__import__('inspect').getsource(mod.makecut)
raw=make(mod.makecut,[(src[src.index('    D=F.pack'):],'''    pre=-si*rho**2*d/(z*(b+2*c*z))
    return L,R,np.column_stack((X[:,0],X[:,1:]@dd)),ix,pre
''')],dict(F=J,frames=frames))
@cache
def setup():one.setup();one.S.features=features;return projector()
def pull(D,ix,pre):
    dd,den=X.pack(D);p,dp=X.pack(np.array([pre],object));ix1=ix.copy();ix1[4]-=1
    v=exterior(dd[:,np.array([ix,ix1]),:]);ss=list(combinations(range(9),7))
    v=v[:,:,[ss.index((0,1,2,3,4,a+5,b+5)) for a,b in combinations(range(4),2)]]
    u=v[:,0];z=v[:,1];a,b=mod.pa,mod.pb
    uu=smul(u[:,a],u[:,b]);uv=smul(u[:,a],z[:,b])+smul(u[:,b],z[:,a])
    def w(q):return smul(smul(uu[:,:,None],q[:,None,:]).reshape(J.N,441),p)
    return [(w(uu),dp*den**28),(w(uv),2*dp*den**28)]
def exact(i,rs,beta):
    contract=setup();L,R,D,ix,pre=raw(i,beta,rs);w=pull(D,ix,pre);cs=J.coords;lk={h:i for i,h in enumerate(cs)}
    out=[]
    for (z,den),target in zip(w,[(2,1,0,1),(2,2,1,0)]):
        hits=[q for h,q in enumerate(cs) if all(x<=y for x,y in zip(q,target)) and np.any(z[h])]
        if not hits:out.append([Q(0)]*9);continue
        lo=tuple(map(min,zip(*hits)));cap=tuple(a-b for a,b in zip(target,lo));J.setring(cap);ix=[lk[q] for q in J.coords]
        wi=[lk[tuple(a+b for a,b in zip(q,lo))] for q in J.coords]
        def convert(A):
            return np.array([J.Q(tuple(x.v[h] for h in ix)) if isinstance(x,J.Q) else x for x in A.flat],object).reshape(A.shape)
        with redirect_stdout(StringIO()):v=contract(convert(L),convert(R),[(cap,[None,None,z[wi]],[1,1,den])])[0]
        out.append([Q(str(a)) for a in v])
    out[1]=[Q(-28,6)*v for v in out[1]]
    return out
def main():
    controls();rs=[(4,-3),(4,-4),(2,3),(-1,2)];fin=W/'A0011-3330-low-Q-marks.json';files=[Path(__file__),W/'A0011_3330_low_normal.py',
      W/'A0011-3330-low-y.json',mod.bw/'B6_Q_orbit_project.py',mod.bw/'B6_Q_pole.py',mod.bw/'B6_orbit_native.dll']
    sig={p.name:digest(p) for p in files}
    q=read(fin) if fin.exists() else dict(inputs=sig,roots={});assert sig==q['inputs']
    from A0010_resume import robust
    def save():
        tmp=fin.with_suffix('.partial');tmp.write_text(json.dumps(q,separators=(',',':')));robust(tmp,fin)
    for beta in (1,-2):
        acc=None
        for i in (0,1,2,4):
            controls();key=f'{beta}/{i}'
            if key not in q['roots']:
                v=exact(i,rs,beta);q['roots'][key]=[[str(z) for z in r] for r in v];save();print(key,flush=True)
            v=np.array([[Q(x) for x in r] for r in q['roots'][key]],object);acc=v if acc is None else acc+v
        assert list(acc[0,:2])==list(map(Q,mod.theorem(rs,2)[2])) and not any(acc[0,2:]),acc
        if beta==1:result=acc
        else:assert np.array_equal(acc,result),(result,acc)
    q['low_mark_y_and_transverse']=[[str(z) for z in r] for r in result]
    q['low_mark_contacts']=[str(z) for z in sum(result)]
    if (W/'A0011-3330-low-normal.json').exists():
        ref=read(W/'A0011-3330-low-normal.json');assert [red(v) for v in sum(result)[:2]]==ref['total']
    save();return q['low_mark_contacts']
if __name__=='__main__':print(json.dumps(main()))
