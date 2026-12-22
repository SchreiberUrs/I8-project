"""Necessary highest-angular conditions on the first derivative at a four-span."""
from itertools import product
import B5_fourspan_mixed as M
E=M.L.E
def run():
    for nu in M.order:
        sec=E.fibre(nu);seen=set()
        for eps in product((1,-1),repeat=3):
            wt=tuple(sorted((a*b for a,b in zip(nu,eps)),reverse=True))
            if sum(wt)%4!=2 or wt in seen:continue
            seen.add(wt);rows={}
            for j,x in enumerate(sec):
                for k,c in E.higher(E.higher(E.extreme(x,eps))).items():rows.setdefault(k,{})[j]=c
            print(nu,eps,wt,len(sec)-len(E.reduce(rows.values(),len(sec))),flush=True)
if __name__=='__main__':run()
