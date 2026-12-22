"""Verify all selected five-ray centers are nonsingular and combine the attained subgroup budgets."""
from five_ray_ward_sites import *
def run(save):
    ranks=ROOT/'five-ray-assignment-ranks.json';costs=ROOT/'cluster-orbit-allocations.json'
    r={tuple(x['parts']):x for x in json.loads(ranks.read_bytes())['rows']}
    totals={};out=[];seeds=sorted({s for row in r.values() for s,f in row['menu']})
    for q in seeds:
        a,_=sample(q,5,(1,1,1,-1,-1));assert all(mod(x) for x in brackets(a))
    for n,parts,h,p,old in json.loads(costs.read_bytes())['partitions']:
        x=r[tuple(sorted(parts))];assert x['orbits_lower']==x['selected']
        assert all(d==v for d,v in x['proof'].values())
        value=p*x['selected'];totals[n]=totals.get(n,0)+value;out.append([n,parts,p,x['selected'],value])
    z=dict(counts=totals,rows=out,regular_five_ray_seeds=seeds,input_sha256={f.name:sha256(f.read_bytes()).hexdigest() for f in (Path(__file__),ROOT/'five_ray_ward_sites.py',ranks,costs)})
    if save:(ROOT/'sharp-assignment-budget.json').write_text(json.dumps(z,indent=2)+'\n',encoding='ascii')
    print(totals,seeds)
if __name__=='__main__':run('--save' in sys.argv)
