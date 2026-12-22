"""Read-only replay of both exact dimension bounds and finite-field image minors."""
from pathlib import Path
import json
from math import prod
from B5_sixplane_11_sizes import main as sizes

def verify():
    root=Path(__file__).resolve().parent
    source=root/'B5_sixplane_11_rank.py'
    code=source.read_text(encoding='utf-8-sig')
    before="if len(res['columns'])>=goal:return"
    assert code.count(before)==1
    ns=dict(__file__=str(source),__name__='sixplane_replay')
    exec(compile(code.replace(before,"assert len(res['columns'])==goal"),str(source),'exec'),ns)
    raw=sizes()
    assert raw==dict(mid=[1273,213],last=222,relation=599)
    result={}
    for mode,rank in [('terminal',222),('middle',665)]:
        ns['run'](mode,rank,0)
        rec=json.loads((root/('B5-11-'+mode+'-rank.json')).read_bytes())
        piv=[r['pivot'] for r in rec['columns']]
        assert len({i for i,a in piv})==rank
        result[mode]=dict(rank=rank,pivot_product_mod_1009=prod(a for i,a in piv)%1009)
    assert sum(raw['mid'])==raw['relation']+result['terminal']['rank']+result['middle']['rank']
    print(raw,result,flush=True)
    return result
if __name__=='__main__':verify()
