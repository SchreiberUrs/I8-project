"""Spurion-charged completed quintics for the soft normal-metric scalar at six fields."""
import B9_quintic_gram as core
import json,hashlib
from itertools import combinations_with_replacement,permutations
from pathlib import Path
from flint import fmpq_mat
from fractions import Fraction as Q
W=core.W

def run(charge):
    k=15 if charge==2 else 240
    core.TEST={k:Q(1)};core.contractions.cache_clear()
    # Four positive chiral bits in the residual mean one more + than - scalar at the bottom.
    words=('+++--','++-ss','+ssss') if charge==2 else ('---++','--+ss','-ssss')
    geoms=[]
    for seed in range(2340,2450):
        try:a,b=core.kin(seed)
        except AssertionError:continue
        geoms.append((seed,a,b,[x*y for x,y in zip(a,b)]))
        if len(geoms)==10:break
    chosen=[];labels=[]
    for word in words:
        terms,rec=core.build(tuple(word),list(combinations_with_replacement(core.pairs,2)))
        rows=[]
        for seed,a,b,mass in geoms:
            val={t:sum(c*core.product_list(a,e)*core.product_list(b,f) for (e,f),c in pc.items()) for t,pc in terms.items()}
            rows.append([sum(val[t]*mass[i]*mass[j] for t,(i,j) in orb) for ed,orb in rec])
        for i,(edges,orb) in enumerate(rec):
            col=[r[i] for r in rows]
            if fmpq_mat([[str(q) for q in r] for r in chosen+[col]]).rank()>len(chosen):
                chosen.append(col);labels.append([word,edges])
                if len(chosen)==5:break
        if len(chosen)==5:break
    assert len(chosen)==5
    m=fmpq_mat([[str(v) for v in c[:5]] for c in chosen]);assert m.det()
    return dict(mask=k,recipes=labels,kinematic_seeds=[v[0] for v in geoms[:5]],matrix=[[str(q) for q in c[:5]] for c in chosen],det=str(m.det()))
def main():
    data={s:run(s) for s in (2,-2)};out=W/'B9-quintic-charged.json'
    out.write_text(json.dumps(dict(charges=data,inputs={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in
                   (Path(__file__),W/'B9_quintic_gram.py',W/'B9-quintic-all.json')}),separators=(',',':'))+'\n',encoding='utf-8')
    print([(s,int(v['det'])%1009) for s,v in data.items()],hashlib.sha256(out.read_bytes()).hexdigest())
if __name__=='__main__':main()
