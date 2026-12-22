"""Reprice the complete A20 portfolio with the indicated per-local-vertex tariff."""
import json,sys
from time import perf_counter
import A0020_price as price
from A0013_angular_transfer import controls
def main():
    st=perf_counter();controls()
    stage=sys.argv[1] if len(sys.argv)>1 else 'orbits'
    mode=sys.argv[2] if len(sys.argv)>2 else 'final_ct_weight'
    read=price.load;units=read('A0021-'+stage)['units']
    rate={k:v['seconds'] for k,v in units.items()}
    def inventory(k):
        d=read(k)
        if k=='A0019-primitive-price-scalar':
            assert set(rate)==set(d['per_local_vertex_price'])
            return dict(d,per_local_vertex_price=rate)
        return d
    price.load=inventory
    try:out=price.calculate(mode)
    finally:price.load=read
    old=read('A0020-price-'+mode.replace('_','-'));x=out['models']['angular,supplied_duals'];n='5,0,4'
    out.update(stage=stage,comparison=dict(A20=old['models']['angular,supplied_duals']['seconds'],new=x['seconds'],
        improvement=old['models']['angular,supplied_duals']['seconds']/x['seconds'],
        bare_five_metric_four_spin=rate[n],upper_raw=out['upper_direct']),seconds=perf_counter()-st)
    print(json.dumps(out,indent=2))
if __name__=='__main__':main()
