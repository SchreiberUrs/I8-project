"""Price the full small-field envelope of each one-marked-line upper before applying its large signed weights."""
from collections import defaultdict,Counter
from functools import cache
from time import process_time
from unittest.mock import patch
import argparse,json,sys
from one_center_upper import COST,ULTRA,read,check_stop,centered,Fields,get_tables,profile,H,C
import new_center_tariffs as base
from bench_b21_join import single_core
def span(blocks):
    rows=[tuple(q) for q in blocks if q]
    if not rows:return []
    if (2,) in rows or len(set(rows))>1:return [2]
    return list(rows[0])
def envelope(fields,options):
    rd={};ps={}
    for key,(bare,_) in fields.paths.items():
        j,l=key;rd[j,l,()]=[[],bare];tags=[defaultdict(lambda:H|C),defaultdict(lambda:H|C)]
        for i,ws in enumerate(options):
            src=[fields.one(i//2,b)[key] for b in ws]
            rd[j,l,(i,)]=[span([x[0][s] for x in src]) for s in range(2)]
            for z in range(2):
                joint=0
                for x in src:joint|=x[1][z]
                tags[z][(i,)]=joint
        for z in range(2):ps[j,z,l]=profile(tags[z],fields.root,{})
    adj=[[any(fields.pair(i//2,b,k//2,c) for b in bs for c in cs) for k,cs in enumerate(options)] for i,bs in enumerate(options)]
    @cache
    def fee(a,b,r):
        ix=sorted((i for i,v in enumerate(r) if v),key=lambda i:r[i],reverse=True)
        m=tuple(r[i] for i in ix);mask=tuple(sum(1<<j for j,k in enumerate(ix) if adj[i][k]) for i in ix)
        return fields.fee(a,b,m,mask)
    return (rd,ps),fee
def main():
    ap=argparse.ArgumentParser();ap.add_argument('version',type=int);ap.add_argument('--mode',default='cheap');z=ap.parse_args()
    sys.set_int_max_str_digits(0);single_core();check_stop();st=process_time()
    terms=read(COST/f'ternary-upper-lines-{z.version}-{z.mode}.json');rule=read(COST/terms['source']);data=read(COST/'single-site-kernels.json')
    cs=centered();cen=cs[terms['site'][0]][terms['site'][1]];fields=Fields(cen,read(ULTRA/'rank-three-angular-rule.json')['hard_pairs'],get_tables())
    bases=rule['bases'];out=[];total=0.;unchanged=0.;mix=0.;large=0.;equal=0;bits=0
    for row in terms['terms']:
        check_stop();d=row['slot']+2;ids=row['repeated']+row['base'];counts=[j for j,v in enumerate(row['fiber']) if int(v)]
        ops=[]
        for i,s in enumerate(ids):
            opts=[tuple(data['frequencies'][i]['directions'][bases[i][k]]['physical']) for k in (counts if i==d else [s])]
            bits=max(bits,max(abs(t).bit_length() for b in opts for t in b))
            ops.extend([opts,opts])
        rd,get=envelope(fields,ops)
        with patch.object(base,'lines_at',lambda c,h:rd):result=base.prices(0,cen,get,None,[(0,)*6],located=True)[0]
        fee=result['graph'];actual=row['tariff'];assert result['common']==0 and fee>=actual-2
        if len(counts)==1:assert abs(fee-actual)<2;unchanged+=fee
        else:mix+=fee;large+=actual
        equal+=abs(fee-actual)<2;total+=fee;out.append([len(counts),fee,actual])
    assert abs(terms['numerator_tariff']-large-unchanged)<2
    timings=read(COST/'b21-ternary-height.json');scale=timings['three_basis_transposition_wall_s']/timings['inputs'][3]['wall_s']
    old=rule['offers'][0]['total'];common=terms['common'];threshold=(old-common-unchanged)/mix
    result=dict(source=f'ternary-upper-lines-{z.version}-{z.mode}.json',rows=out,envelope_total=total+common,common=common,
        direct_small_numerator=unchanged,marked_envelope_numerator=mix,direct_large_marked=large,unchanged_tariff_terms=equal,
        max_small_field_bits=bits,break_even_marked_wall_factor=threshold,b21_transposed_over_small=scale,
        sensitivity_using_single_b21_factor=common+unchanged+scale*mix,cpu_s=process_time()-st)
    check_stop();(COST/f'mark-transpose-{z.version}-{z.mode}.json').write_text(json.dumps(result,separators=(',',':'))+'\n','ascii')
    print('small-envelope total',result['envelope_total'],'mixed-only break-even',threshold,'B21 sensitivity',
          result['sensitivity_using_single_b21_factor'],'equal term prices',equal,'CPU',round(result['cpu_s'],2),flush=True)
if __name__=='__main__':main()
