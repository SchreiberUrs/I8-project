"""Apply the independent self-complement normalizer cuts to the prior cumulative ledger."""
import json
from A0019_primitive_price import load
def main():
    src=load('A0022-support');tw=load('A0022-orthogonal-twist')['rows'];rows=src['per_arity']
    for n,c in tw.items():
        v=rows[n];assert v['three_plane_intrinsic']==c['previous'];v['three_plane_intrinsic']=c['bound']
        v['new_total']=min(v['new_total'],v['three_plane_restriction_kernel_with_jets']+c['bound'])
        for tag in ('above_three','above_four','above_five'):v[tag]=min(v[tag],v['new_total'])
    static=src['angular_rank_caps']
    def ab(k):return 1+sum(v[k] for v in rows.values())
    h=[ab('new_total'),ab('above_three'),min(ab('above_four'),static[0]),min(ab('above_five'),static[1]),*static[2:]]
    print(json.dumps(dict(source='A0022-support',per_arity=rows,total=h[0],above_three=h[1],cumulative=h,rank_bins=[a-b for a,b in zip(h,h[1:])]),indent=2))
if __name__=='__main__':main()

