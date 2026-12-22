"""Offer checked disjoint partial compilations to the existing pure product menu."""
import json,sys
from hashlib import sha256
from price_root_profiles import COST,read,check_stop
def main():
    src=COST/'uniform-root-sector.json';base=read(src)['rows'];rates=[r['separate'].copy() for r in base]
    hits=set();controls=[];evidence={}
    for name in sys.argv[1:]:
        assert name.isalnum();p=COST/f'frozen-tree-{name}.json';z=read(p);evidence[name]=sha256(p.read_bytes()).hexdigest()
        for r in z['rows']:
            i=r['id'];assert r['previous']==base[i]['separate']
            rates[i]=[min(a,b) for a,b in zip(rates[i],r['selected'])];hits.add(i)
        controls.append([name,z['queries'],z['native_cpu_s']])
    rows=[dict(id=i,separate=v) for i,v in enumerate(rates)];check_stop()
    (COST/'uniform-root-frozen.json').write_text(json.dumps(dict(rows=rows,controls=controls,profiles=sorted(hits),inputs=evidence,
        original_sha256=sha256(src.read_bytes()).hexdigest()),separators=(',',':'))+'\n','ascii')
    print('checked pure profiles',len(hits),'compiled counts',sum(q[1] for q in controls),flush=True)
if __name__=='__main__':main()
