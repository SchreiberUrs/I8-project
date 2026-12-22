"""Reprice the shared rank-three period setup by ordinary common momentum sites."""
from five_ray_ward_sites import *
def run(save):
    track=ROOT.parent.parent/'loop'/'two-loop-A'/'work'
    proc=track/'A0022-price-joint1.json';base=track/'A0021-price-pooled.json'
    bound=ROOT/'ordinary-site-bounds.json';previous=ROOT/'parity-kernel-allocation-reflected.json'
    read=lambda p:json.loads(p.read_bytes());old=read(proc);G=read(base)['all_species_blind_geometries']
    nums={str(x['n']):x['ordinary_sites_sufficient'] for x in read(bound)['rows']};ph=old['rank_phase_data']
    original=old['all_common_sites'][0];pre=read(previous)
    rows=[]
    # A22 already places the four-field cost outside this arity-5..9 pooled charge.
    for a,oldnum in original.items():
        n=int(a);geoms=sum(G[a]);rate=max(ph[str(k)]['common'] for k in range(4,max(4,n+n%2)+1,2))
        rows.append([n,oldnum,nums[a],geoms,rate,oldnum*geoms*rate,nums[a]*geoms*rate])
    check=sum(x[-2] for x in rows);assert abs(check-old['period_setup'][0])<1
    new=sum(x[-1] for x in rows);ps=list(old['period_setup']);ps[0]=new;totalperiod=sum(ps)
    assert abs(sum(old['period_setup'])-pre['periods'])<1
    val=pre['lower']+pre['upper']+totalperiod
    z=dict(input_sha256={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),proc,base,bound,previous,track/'A0022_price.py')},rows=rows,old_periods=pre['periods'],rank_three=new,periods_by_rank=ps,periods=totalperiod,lower=pre['lower'],upper=pre['upper'],total=val,saving=pre['total']-val,lower_capacity=pre['starting_capacity'],upper_capacity=65276)
    if save:(ROOT/'common-ordinary-periods.json').write_text(json.dumps(z,indent=2)+'\n',encoding='ascii')
    print(z['rank_three'],z['periods'],z['total'],z['saving'])
if __name__=='__main__':run('--save' in sys.argv)
