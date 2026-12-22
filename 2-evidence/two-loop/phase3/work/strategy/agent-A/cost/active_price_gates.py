"""Attribute paid tariff thresholds to literal lower profiles before choosing additional controlled pilots."""
import argparse,json
import numpy as np
from price_root_profiles import COST,ULTRA,check_stop,read
from bench_b21_join import single_core
def main():
    ap=argparse.ArgumentParser();ap.add_argument('label');z=ap.parse_args();assert z.label.isalnum();single_core();check_stop()
    raw=np.array([r['separate'] for r in read(COST/f'uniform-root-{z.label}.json')['rows']]);eff=np.array(read(COST/f'{z.label}-ward-profiles.json')['effective_prices'])
    db=read(ULTRA/'simplex-global-profile-price-02468.json')['rows'];out={}
    for tag in ('88','92'):
        src=read(COST/f'cycle6-{z.label}-portfolio-{tag}.json');rows=[]
        for r in sorted(src['cells'],key=lambda s:s['spent']*s['tariff'],reverse=True):
            price=r['tariff'];n=r['spent']
            if not n or price*n<1e12:continue
            idx=np.argwhere(np.isclose(raw,price,rtol=1.e-10,atol=.002));ei=np.argwhere(np.isclose(eff[:,:4],price,rtol=1.e-10,atol=.002))
            candidates=sorted({int(i) for i,j in idx});rows.append(dict(tariff=price,charged_readings=n,exposure=n*price,
                direct_profiles=candidates[:24],direct_count=len(candidates),effective_count=len(ei),
                histogram=[db[i][1] for i in candidates[:4]],ranks=sorted({int(j)+3 for i,j in idx})))
        out[tag]=rows
        for r in rows[:7]:print(tag,round(r['exposure']/1e12,2),'T',r['direct_profiles'][:8],r['ranks'],r['effective_count'],flush=True)
    check_stop();(COST/f'active-gates-{z.label}.json').write_text(json.dumps(out)+'\n','ascii')
if __name__=='__main__':main()
