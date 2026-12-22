"""Intersect missing label-type capacity with the actual axial normal spins.

The fixed common eight-plane supplies Spin(5) times Spin(3) at the
three-plane stratum. Only one axial line is needed per even normal spin.
"""
from functools import cache
from collections import defaultdict
from price_root_profiles import COST,ULTRA,read

class AngularCaps:
    def __init__(self):
        base=read(COST/'partial-shape-capacity.json')['rows']
        jet=read(COST/'partial-jet-capacity.json')
        # The angular archive covers every positive unfiltered label ceiling
        # after the horizontal screens in this nine-field calculation.
        assert jet['retained_fallback']==0
        h1=read(ULTRA/'three-plane-jet-fibres.json')['rows'][-1]
        h2=read(ULTRA/'horizontal-label-intervals.json')['rows'][-1]
        self.angular={(tuple(nu),tuple(b)):tuple(ang) for nu,b,L,m,ang in h1['rows']}
        self.label={(tuple(nu),tuple(b)):U for nu,b,L,U,ints in h2['rows'] if U}
        self.targets={}
        for old,v in zip(base,jet['rows']):
            assert old['shape']==v['shape'];key=v['w'],','.join(map(str,v['shape']))
            tbl={};spin={tuple(nu):m for nu,L,m,q in v['terms']}
            for b,m,L0 in old['labels']:
                b=tuple(b)
                for nu,mul in spin.items():
                    if (nu,b) in self.label:tbl[nu,b]=mul*m
            cap=[sum(self.label[k]*q for k,q in tbl.items() if len(k[0])==d) for d in range(6)]
            assert cap==v['one_weight_by_normal_rank']
            self.targets[key]=tbl
        # The raw fixed-weight multiplicity contains every allowed even-spin
        # line of that or a higher spin. At maximal weight both counts agree.
        self.validation=0
        for w in (2,4,6,8,10):
            full=[v for (ww,h),v in self.targets.items() if ww==w]
            for k in self.label:
                raw=sum(v.get(k,0) for v in full)
                physical=sum(self.angular[k][w//2-1:])
                assert raw>=physical,(w,k,raw,physical)
                if w==10:assert raw==physical,(w,k,raw,physical)
                self.validation+=1

    @cache
    def deficits(self,w,d,missing):
        tables=[self.targets[w,h] for h in missing]
        ans={}
        for stop in range(w+2,13,2):
            total=0
            for key,L in self.label.items():
                nu,b=key
                if len(nu)!=d:continue
                raw=sum(v.get(key,0) for v in tables)
                angular=sum(self.angular[key][w//2-1:stop//2-1])
                total+=L*min(raw,angular)
            ans[stop]=total
        return tuple(ans.items())
if __name__=='__main__':
    a=AngularCaps();print('block inequalities checked',a.validation)
    for d in range(4):
        hs=('4,3,3,3,3','4,4,3,3,2','5,3,3,3,2')
        print('normal rank',d,'one missing',a.deficits(2,d,hs[:1]),'three missing',a.deficits(2,d,hs),flush=True)
