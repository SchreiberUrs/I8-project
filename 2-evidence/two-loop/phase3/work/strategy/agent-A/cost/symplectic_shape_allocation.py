"""One-charge missing-shape ceilings resolved by the symplectic flavour representation."""
from functools import cache
import numpy as np
from partial_angular_caps import AngularCaps
from price_root_profiles import COST,read

class SymplecticCaps(AngularCaps):
    def __init__(self):
        super().__init__()
        data=read(COST/'symplectic-angular-caps.json')
        self.beta=[tuple(b) for b in data['label_types']]
        self.internal={tuple(nu):np.asarray(v,np.int64) for nu,v in data['internal']}
        self.pleth={','.join(map(str,r['s'])):(np.asarray(r['b'],np.int64),np.asarray(r['c'],np.int64))
                    for r in data['shapes']}
        raw={(w,tuple(b)):np.asarray(v,np.int64) for w,b,v in data['angular']}
        self.ang={}
        for w in (2,4,6,8,10):
            total=np.zeros((len(self.beta),len(data['sp_weights'])),np.int64)
            for v in range(w,11,2):
                total=total+np.stack([raw[v,b] for b in self.beta]);self.ang[w,v+2]=total
        self.horiz={nu:np.asarray([self.label.get((nu,b),0) for b in self.beta],np.int64) for nu in self.internal}

    @cache
    def deficits(self,w,d,missing):
        old=dict(super().deficits(w,d,missing));out={}
        miss=np.zeros_like(self.ang[w,12])
        for key in missing:
            b,c=self.pleth[key];miss+=b[:,None]*c
        for stop in old:
            upper=np.minimum(miss,self.ang[w,stop])
            out[stop]=sum(int(self.horiz[nu]@(upper@v)) for nu,v in self.internal.items() if len(nu)==d)
            assert 0<=out[stop]<=old[stop],(w,d,stop,out[stop],old[stop])
        return tuple(out.items())

if __name__=='__main__':
    tab=SymplecticCaps()
    for d in range(4):
        cases=['4,3,3,3,3','4,4,3,3,2','5,3,3,3,2','4,4,4,2,2','5,4,3,2,2','8,7,1,0,0']
        for k in (1,3,6):
            m=tuple(cases[:k]);print('normal rank',d,'missing',k,'before',tab.__class__.__mro__[1].deficits(tab,2,d,m),'after',tab.deficits(2,d,m))
