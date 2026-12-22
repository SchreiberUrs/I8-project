"""Independent quartic body and induced cubic flux-current controls."""
import json
from itertools import combinations
from check_four_wave import fixture, read, vec
from quartic_flux_contact import *
from four_wave_read import inputs,sources
from wave_jets import Waves,unit
from component_laws import axes
def waves(w):
    k=tuple(tuple(map(Q,z['p'])) for z in w)
    C=tuple({sum(1<<a for a in I):Q(x) for *I,x in s['entries']} for s in w)
    return k,C,tuple(flux(p,c) for p,c in zip(k,C))

def check():
    reads={};active=[False,False]
    for n in range(4):
        w=fixture('C4')
        if n==1:
            for x in w:x['entries']=[[3,4,5,1]]
        if n==2:
            w[2]['p']=vec((0,-1),(1,Q(3,5)),(2,Q(4,5)))
            w[3]['p']=vec((0,-1),(1,Q(-3,5)),(2,Q(-4,5)))
            for j,x in enumerate(w):x['entries'].append([3,7,10,Q(j+1,3)])
        if n==3:
            w[2]['p']=[-x for x in w[0]['p']];w[3]['p']=[-x for x in w[1]['p']]
        k,C,F=waves(w);ref=read(w)
        for r in (1,2):
            separate=vertex(k,F,r,parts=True)
            assert sum(separate)==ref['M'+str(r)][0],(n,r,separate,ref)
            active=[a or bool(b) for a,b in zip(active,separate)]
            reads[str((n,r))]=list(map(str,separate))
        W,fields=inputs(w)
        for i,j in combinations(range(4),2):
            mask=(1<<i)|(1<<j);S,T,_=sources(W,fields,mask)
            tab=tuple({k:v[2*mask] for k,v in arr.items()} for arr in (S,T))
            assert currents(F[i],F[j])==tab
    assert all(active)
    w=fixture('C4');k,C,F=waves(w)
    H=h7(k[:3],F[:3],indices=F[3])
    hread=sum(sign(m,2047^m)*x*H.get(2047^m,0) for m,x in F[3].items())
    assert hread==192 and hread==-vertex(k,F)
    # Check the variational adjoint even away from mass shell and in an
    # independent-F extension. The test momentum carries minus the body sum.
    kh=list(k[:3]);kh[1]=vec((0,3),(3,-1),(8,2));kt=tuple(-sum(x) for x in zip(*kh))
    ft={m:Q(j+3,5) for j,m in enumerate(F[3])}
    H=h7(kh,F[:3],indices=ft)
    adj=sum(sign(m,2047^m)*x*H.get(2047^m,0) for m,x in ft.items())
    assert adj and adj==-vertex(kh+[kt],F[:3]+(ft,))
    return dict(separated_amplitudes=reads,current_norm_test=str(hread),offshell_adjoint=str(adj),
                current_pairs=24)
if __name__=='__main__':print(json.dumps(check()))
