"""Reconcile each lower staircase with verified physical upper alternatives and their own support counts."""
from pathlib import Path
import argparse,json
from price_root_profiles import COST,read,check_stop
def main():
    p=argparse.ArgumentParser();p.add_argument('label');p.add_argument('--tag',required=True);z=p.parse_args()
    assert z.label.isalnum() and z.tag.isalnum();check_stop();candidates=[]
    def reg(name,cost,nodes,products,kind,src):
        candidates.append(dict(name=name,upper=cost,upper_nodes=nodes,strict_products=products,kind=kind,source=src))
    original=read(COST/'multi-upper-dual-7-24-uniform.json')['variants'][0];oldsmall='passive-ghost-pure.json';oldlarge='passive-ghost-mixed.json'
    reg('sixteen centered wave pairs',read(COST/oldsmall)['full'],original['nodes'],original['active'],'small',oldsmall)
    reg('sixteen centers with mixed singletons',read(COST/oldlarge)['full'],44584,152,'large',oldlarge)
    for path in sorted(COST.glob('single-site-rule-*.json')):
        data=read(path)
        for u in data['offers']:
            assert u['verified']==376
            reg(('one center' if u['single'] else 'cost-ordered mix')+' / '+path.stem,u['total'],u['nodes'],len(u['rows']),'small',path.name)
    for path in sorted(COST.glob('ternary-upper-lines-*.json')):
        u=read(path);reg('one mixed singleton / '+path.stem,u['total'],u['nodes'],u['products'],'large',path.name)
    for path in sorted(COST.glob('ray-exact-upper-*.json')):
        u=read(path)
        for r in u['offers']:
            reg('ray incidence / '+r['name'],r['total'],r['nodes'],r['products'],r['kind'],path.name)
    for path in sorted(COST.glob('block-priced-upper-*.json')):
        data=read(path)
        for r in data['offers']:
            reg('normalized block / '+r['name'],r['total'],r['nodes'],r['products'],r['kind'],path.name)
    for path in sorted(COST.glob('hybrid-upper-*.json')):
        data=read(path)
        for r in data['offers']:
            reg(r['name'],r['total'],r['nodes'],r['products'],r['kind'],path.name)
    for path in sorted(COST.glob('geometry-upper-*.json')):
        data=read(path);assert data['per_product_nodes']>0
        for r in data['offers']:
            reg(r['name']+' / '+path.stem,r['total'],r['nodes'],r['products'],r['kind'],path.name)
    for path in sorted(COST.glob('linear-upper-*.json')):
        data=read(path);check=COST/path.name.replace('linear-upper-','linear-controls-')
        if not check.exists():continue
        assert len(read(check)['controls'])==3
        for r in data['offers']:reg(r['name']+' / '+data['linear_center'],r['total'],r['nodes'],r['products'],r['kind'],path.name)
    for memo in ('88','92'):
        src=f'cycle6-{z.label}-portfolio-{memo}.json';L=read(COST/src);base=read(COST/f'cycle6-combined-formpilot-{memo}.json')
        assert L['capacity']==base['lower_ceiling'] and abs(L['periods']-base['lower_shared_periods'])<1 and L['lower']<=base['lower_graphs']+2
        offers=[dict(**u,total=L['lower']+L['periods']+u['upper'],ceiling=L['capacity']+u['upper_nodes']) for u in candidates]
        small=min((u for u in offers if u['kind']=='small'),key=lambda u:u['total']);mixed=min(offers,key=lambda u:u['total'])
        least=min(offers,key=lambda q:(q['ceiling'],q['total']))
        result=dict(memo=memo,original=base['original'],lower_source=src,lower_graphs=L['lower'],lower_shared_periods=L['periods'],lower_ceiling=L['capacity'],
            small=small,alternative=mixed,smallest_support=least,offers=offers)
        check_stop();(COST/f'{z.tag}-combined-{memo}.json').write_text(json.dumps(result,indent=2)+'\n','ascii')
        print(memo,'lower',result['lower_graphs'],'small',small['total'],'conditional',mixed['total'],'support',least['ceiling'],flush=True)
if __name__=='__main__':main()
