"""Independent physical sign and radial/chamber checks for first-higher 3321 B0 walls."""
from A0011_outer_velocity import factor as radial,walls,central,bw,rays,br
from A0011_outer_toric import factor
from A0011_outer_bound import main as pure
from B6_gx_absolute import component
from A0010_gxwall import node
from A0010_verify_matrix import W,controls,read
from replay_A0010 import digest
from fractions import Fraction as Q
from types import FunctionType
from pathlib import Path
from itertools import combinations
import json
def signs(A,j):
    def fr(side):
        rs=((2,7),(-3,5),(4,-1),(5,9));xi=(7,-3,4,11)
        for f in ((2,-1,3,5),(1,2,-3,7),(3,7,-5,2),(13,17,19,23),(-3,9,11,14)):
            ss=list(map(Q,f));ss[j-3]=0;l,t,a=node(side,ss,xi,rs)
            ss[j-3]=1;l,t,b=node(side,ss,xi,rs)
            if b==a or not a:continue
            ss[j-3]=-a/(b-a);l,t,m=node(side,ss,xi,rs);assert m==0
            mat=[[sum(l[k][a]*t[k][b] for k in side) for b in (0,1)] for a in (0,1)]
            u=next((k for k in (0,1) if mat[0][k]),None)
            if u is None:continue
            p=(Q(1),mat[1][u]/mat[0][u]);d=tuple(mat[0]);tail=[k for k in range(7) if k not in side]
            ll=l+[p];tt=t+[d]
            if all(br(ll[i],ll[k])*br(tt[i],tt[k]) for inds in (list(side)+[7],tail+[7]) for i,k in combinations(inds,2)):
                return l,t,p,d,tail
        raise ValueError(side)
    comp=FunctionType(component.__code__,dict(component.__globals__,frame=fr))
    # Same soft hole for these two flavours; all eight share it.
    # Move it through the four labels to select a nonvanishing configuration.
    for k in range(4):
        w=sum((1,0,3,2)[3*int(n!=k)]<<(2*n) for n in range(4))
        try:a,b=comp(A,[w]*4)
        except (ZeroDivisionError,StopIteration):continue
        if b:assert a==-b,(A,j,k,a,b);return dict(hole=k,physical=str(a),stripped=str(b))
    # In this split the two fixed hard holes can exhaust one daughter;
    # a common choice of the soft holes must still give a nonzero component.
    raise ValueError(('no nonzero control',A,j))
def main():
    controls();src=['A0011_wall_audit.py','A0011_outer_velocity.py','A0011_outer_toric.py','A0011_wall_series.py','A0011_outer_bound.py','A0011_velocity_source.py']
    files=[W/q for q in src]+[bw/q for q in ['B6_gx_absolute.py','B6_triple_wall.py','B6_wall_symbol.py','B6_gx_wallfive.py',*[f'B6-3321-r0-c{i}.npy' for i in (2,3,4)]]]
    pure_rows=pure();assert json.loads(json.dumps(pure_rows))==read(W/'A0011-outer-bound.json')
    for h in (0,1):
        a=(2+h,0,0,1);assert radial((0,3,6),6,a,h)==factor((0,3,6),6,a,h)
    subsets=[];out=[];rs=rays()
    for j in range(4,7):
        vals=[]
        for A in walls(j):
            controls();physical=signs(A,j)
            low=factor(A,j,(2,0,0,1),0)
            expected=0
            if len(set(A)&{0,1,2})==1 and A[1:]==(3,6):
                h=((1,0),(0,1),(-1,-1))[A[0]]
                expected=16*br(h,rs[0])**2*br(h,rs[3])
            assert Q(low)==expected,(A,j,low,expected)
            hi=factor(A,j,(3,0,0,1),1);vals.append(Q(hi))
            subsets.append(dict(side=A,marked=j,minimal=low,velocity=hi,sign_control=physical))
        out.append(str(sum(vals)))
    return dict(mixed=subsets,pure_bounds=pure_rows,by_mark=out,total=str(sum(map(Q,out))),sha256={p.name:digest(p) for p in files})
if __name__=='__main__':print(json.dumps(main(),indent=1))

