"""Resume the ordered Q pole receipt using the filtered exact numerator evaluator."""
from pathlib import Path
from hashlib import sha256
from time import perf_counter
import json,sys
import B6_Q_exchanges as ordered
import B6_Q_radial_contract as radial
from B6_io import save
W=Path(__file__).parent

def run(jobs):
    args=[W/n for n in ['B6_Q_radial_run.py','B6_Q_radial_contract.py','B6_Q_filtered_poles.py','B6_simple_gauge.py','B6_Q_exchanges.py','B6_Q_order.py','B6_Q_pole.py','B6-3111-coherent.json','B6-3111-all-flag0.json']]
    ids={p.name:sha256(p.read_bytes()).hexdigest() for p in args}
    rp=W/'B6-3111-Q-radial-controls.json'
    record=json.loads(rp.read_bytes()) if rp.exists() else dict(inputs=ids,independent={},new={})
    assert record['inputs']==ids
    import B6_exact_pull as ep
    ep.DOC=json.loads((W/'B6-3111-coherent.json').read_bytes())
    K=(1,3,1,1);ep.cut.alpha={k+3:3-x for k,x in enumerate(K)}
    baseline=json.loads((W/'B6-3111-Q-poles-0.json').read_bytes())
    for j,i,th in [(3,6,1),(5,6,1)]:
        key=f'{j}/{th}/{i}'
        if key in record['independent']:continue
        p=radial.pick(j,i,th,0,ep.af.shortlist(j,th,0))
        q=[[str(x) for x in row] for row in p]
        assert q==baseline['values'][key]['values'] and any(x!='0' for row in q for x in row)
        record['independent'][key]=q;save(rp,record)
    def pick(j,i,th,fi,direct,order):
        st=perf_counter();val=radial.pick(j,i,th,fi,direct,order)
        record['new'][f'{j}/{th}/{i}']=dict(seconds=round(perf_counter()-st,2),values=[[str(x) for x in row] for row in val])
        save(rp,record)
        return val
    ordered.pick=pick
    ordered.run(0,'3111',jobs)
if __name__=='__main__':run(list(map(int,sys.argv[1:])) or [6,4])

