"""The two quintic longitudinal outer mixed and all-soft triple contributions for 3321 B1."""
import A0011_B1_y_wall as a
import A0011_quintic_walls as q
from types import FunctionType
from itertools import combinations
from pathlib import Path
from fractions import Fraction as Q
import json
def inject(fn,**kw):return FunctionType(fn.__code__,dict(fn.__globals__,**kw),argdefs=fn.__defaults__)
def main():
    a.controls();out={};s=[Q(0),Q(0)]
    for j in (4,5,6):
        for spin in (3,4):
            w=a.profile(j,spin);weights=lambda r,c:w
            factor=inject(q.factor,expr=inject(q.expr,words=weights))
            outer=inject(q.pure,expr_pure=inject(q.expr_pure,words=weights))
            for h in (0,1):
                alpha=(2+h,0,0,1)
                for A in q.walls(j):
                    a.controls();v=factor(A,j,alpha,h,seed='E') if w else '0'
                    out[f'{j}/{spin}/{h}/'+''.join(map(str,A))]=v;s[h]+=Q(v)
                for A in combinations(range(3,7),3):
                    if j not in A or min(A)>=j:continue
                    v=outer(A,j,alpha,h) if w else '0'
                    out[f'{j}/{spin}/{h}/'+''.join(map(str,A))]=v;s[h]+=Q(v)
    return dict(slots='3321 B1 raised k1, y component only',mixed_and_all_soft_triple_extreme_E=list(map(str,s)),GS_zero_on_extreme=True,
      pieces=out,inputs={p.name:a.digest(p) for p in (Path(__file__),a.W/'A0011_B1_y_wall.py',a.W/'A0011_quintic_walls.py',a.W/'A0011-quintic-wall-sum.json')})
if __name__=='__main__':print(json.dumps(main(),indent=1))
