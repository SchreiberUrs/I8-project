"""Necessary price before every GL(5) component even has a raw nine-slot coefficient."""
from itertools import combinations_with_replacement
from collections import defaultdict
import json
from cyclic_nine_grades import BothMenus,seed_table,COST,check_stop
def main():
    m=BothMenus();v,known=m.history();v=m.conservative(v,known)
    W=(2,4,6,8,10);rows=[]
    for w in W:
        check_stop()
        group=defaultdict(list)
        for i,q in enumerate(m.q):
            if sum(q)==-2*w:group[tuple(sorted(4+x for x in q))].append(i)
        shapes=[tuple(reversed(x)) for x in combinations_with_replacement(range(9),5) if sum(x)==20-2*w]
        allowed={}
        for sh in shapes:
            deg=[2+sum(a>j for a in sh) for j in range(8)]
            # Gale-Ryser. The first k column-heights sum at most sum_i min(k,h_i).
            allowed[sh]=[h for h in group if all(sum(deg[:k])<=sum(min(k,t) for t in h) for k in range(1,9))]
            assert allowed[sh]
        for r in range(3,7):
            fees={h:max(v[i][r-3] for i in ids) for h,ids in group.items()}
            floor,sh=max((min(fees[h] for h in hs),sh) for sh,hs in allowed.items())
            old=m.family[w,r][0]
            rows.append(dict(w=w,r=r,single_coefficient_floor=floor,limiting_shape=sh,archived=old))
            print(w,r,round(floor/old,4),sh,flush=True)
    (COST/"nine-grade-dimension-screen.json").write_text(json.dumps(dict(profiles=len(known),rows=rows),indent=2)+"\n","ascii")
if __name__=="__main__":main()
