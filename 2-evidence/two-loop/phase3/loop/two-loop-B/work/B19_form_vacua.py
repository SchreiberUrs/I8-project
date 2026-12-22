"""Certify four charge-eigenstate three-form Clifford vacua for the shared hard quartet."""
from fractions import Fraction as Q
from functools import cache
from itertools import combinations
import argparse
import numpy as np
from B14_four_vacua import determinant
from B18_flags import publish
from B19_curves import centre,DUAL
from B19_pauli_data import gammas,sign


def compute():
    gamma=gammas()
    @cache
    def blade(mask):
        if not mask:return np.eye(32,dtype=np.int64)
        d=mask&-mask;i=d.bit_length()-1;other=mask^d;j=DUAL[i]
        z=gamma[i]@blade(other)
        if other>>j&1:z-=(-1)**(other% (1<<j)).bit_count()*blade(other^(1<<j))
        return z
    def addition(pivots,app):
        found=[]
        for n,raw in enumerate(app):
            if not any(raw):continue
            v=list(map(Q,map(int,raw)))
            for key,b in sorted(pivots.items()):
                t=v[key]
                if t:v=[a-t*c for a,c in zip(v,b)]
            k=next((j for j,q in enumerate(v) if q),None)
            if k is not None:
                pivots[k]=[q/v[k] for q in v];found.append(n)
        return found
    ps=centre(9)[:4];records=[];orig=[];total={};proof=[]
    for idx,(p,sp) in enumerate(zip(ps,[(2,3,4)]*2+[(7,8,9)]*2)):
        mask=sum(1<<k for k in sp)
        flux={mask|(1<<a):v*sign(1<<a,mask) for a,v in enumerate(p) if v and not mask>>a&1}
        zero=np.zeros((32,32),dtype=np.int64)
        f=sum((c*blade(k) for k,c in flux.items()),zero.copy())
        r=[]
        for a in range(11):
            it=sum((c*(-1)**(k% (1<<a)).bit_count()*blade(k^(1<<a)) for k,c in flux.items() if k>>a&1),zero.copy())
            r.append(gamma[DUAL[a]]@f-3*it)
        # Multiplying each vector-spinor test by p wedge quotients its pure gauge.
        # Any one nonzero momentum pivot supplies a complete quotient chart.
        x=next(i for i,q in enumerate(p) if q)
        physical=np.concatenate([p[x]*r[b]-p[b]*r[x] for b in range(11) if b!=x])
        local_rows=addition({},physical);new=addition(total,physical)
        assert len(new)==len(local_rows)==8,(idx,len(new),len(local_rows))
        orig.extend(physical[new]);proof.append(new)
        records.append({'p':list(p),'three_form_indices':sp,'momentum_pivot':x,'creation_rank':len(new)})
    det=determinant(orig)
    assert det and len(total)==32
    return {'hard_states':records,'thirty_two_minor':str(det),'selected_rows_within_each_leg':proof,
            'normal_weights':[1,1,-1,-1],'four_wave_Clifford_orbit':2**32,
            'polarisations':'e2 wedge e3 wedge u or f2 wedge f3 wedge v, zero-based tangent indices',
            'scope':'first closed Ward tensor; rank-four hard momenta can remain fixed on every higher-rank recoil'}


if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--verify',action='store_true');v=ap.parse_args()
    r=compute();publish('B19-form-vacua.json',r,v.verify);print(r['thirty_two_minor'],r['normal_weights'])

