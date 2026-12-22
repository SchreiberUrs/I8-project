"""Combine a completed lower allocation with the independently priced upper implementation."""
import argparse,json
from price_root_profiles import COST,check_stop,read
def main():
    p=argparse.ArgumentParser();p.add_argument('label');p.add_argument('--upper',default='passive-ghost');z=p.parse_args()
    assert z.label in ('formpilot','fullform') and z.upper=='passive-ghost'
    pure=read(COST/(z.upper+'-pure.json'));mixed=read(COST/(z.upper+'-mixed.json'));factor=read(COST/'upper-polarization-factors.json')['counts']
    assert pure['common']==mixed['common'] and factor['original']==231 and factor['factored']==152
    for name in ('88','92'):
        check_stop();old=read(COST/('cycle6-'+z.label+'-portfolio-'+name+'.json'));lower=old['lower'];shared=old['periods']
        assert abs(pure['full']+pure['saved']-old['upper'])<3 and abs(mixed['full']+mixed['saved']-old['mixed_wave_upper'])<3
        result=dict(memo=name,original=old['old_total'],lower_graphs=lower,lower_shared_periods=shared,lower_ceiling=old['capacity'],
            upper_common=pure['common'],pure_upper=pure['full'],pure_total=lower+shared+pure['full'],pure_upper_products=factor['original'],
            pure_upper_elementary=factor['original_nodes'],pure_total_ceiling=old['capacity']+factor['original_nodes'],
            mixed_upper=mixed['full'],mixed_total=lower+shared+mixed['full'],mixed_upper_products=factor['factored'],
            mixed_upper_elementary=factor['factored_nodes'],mixed_total_ceiling=old['capacity']+factor['factored_nodes'],
            lower_source='cycle6-'+z.label+'-portfolio-'+name+'.json',upper_source=z.upper)
        check_stop();(COST/('cycle6-combined-'+z.label+'-'+name+'.json')).write_text(json.dumps(result,indent=2)+'\n','ascii')
        print(name,result['pure_total'],result['mixed_total'],result['mixed_total_ceiling'],flush=True)
if __name__=='__main__':main()
