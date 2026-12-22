"""Gauge, species, permutation and factorization tests on actual tree-current reads."""
from four_wave_read import *
from check_component_laws import vec
def momenta():
    return [vec((0,1),(1,1)),vec((0,1),(1,-1)),vec((0,-1),(2,1)),vec((0,-1),(2,-1))]
def field(kind,p,entries):return dict(kind=kind,p=p,entries=entries)
def spin_wave(p,axis,ph,start):
    # Polarization v times chi=slash(k) slash(v) u. Both v and k are null
    # and orthogonal. Thus gamma.psi, k.psi, and slash(k) psi all vanish.
    W=Waves([]);sp={j:unit(0,((j+1)*(j+start+3)+2*start)%13-6) for j in range(32)}
    pol={axis:ONE,axis+1:unit(0,ph,1)}
    chi=total((j,W.mul(v,z)) for a,v in pol.items() for j,z in act(W,(a,),sp).items())
    chi=slashed(W,p,chi)
    entries=[]
    for a,v in pol.items():
        for j,z in chi.items():
            val=W.mul(v,z)
            entries.append([a,j,[str(val.get(0,0)),str(val.get(1,0))]])
    return field('psi',p,entries)
def fixture(mode):
    k=momenta()
    if mode=='C4':
        return [field('C',p,[[*( (3,4,5) if j%2==0 else (6,7,8)),1]]) for j,p in enumerate(k)]
    if mode=='h4':
        return [field('frame',p,[[3,4,1],[4,3,1]]) for p in k]
    if mode=='2psi2C':
        k[2]=vec((0,-1),(1,Q(3,5)),(2,Q(4,5)))
        k[3]=vec((0,-1),(1,Q(-3,5)),(2,Q(-4,5)))
        return [spin_wave(k[0],4,-1,0),spin_wave(k[1],4,1,1),
                field('C',k[2],[[3,5,6,1]]),field('C',k[3],[[3,5,6,1]])]
    if mode=='2h2C':
        return [field('frame',k[0],[[3,4,1],[4,3,1]]),field('C',k[1],[[4,5,6,1]]),
                field('frame',k[2],[[3,4,1],[4,3,1]]),field('C',k[3],[[4,5,6,1]])]
    raise ValueError(mode)
def read(w):return amplitude(*inputs(w))
def basic():
    facts={}
    for mode in ('C4','h4','2h2C','2psi2C'):
        w=fixture(mode);v=read(w);facts[mode]=encode(v['M2'])
        assert any(v['M2']),mode
        for j in range(2):assert 10*v['M2'][j]==3*v['P']*v['M1'][j]
    w=fixture('C4');w[0]=field('C',w[0]['p'],[[0,3,4,1],[1,3,4,1]])
    assert not any(read(w)['M2'])
    w=fixture('h4');w[0]=field('frame',w[0]['p'],[[0,3,1],[1,3,1]])
    assert not any(read(w)['M2'])
    w=fixture('2psi2C');a=read(w);w[0],w[1]=w[1],w[0]
    assert read(w)['M2']==scale0(a['M2'],-1)
    # A collinear pair has q^2=0. Its cleared local amplitudes remain defined.
    w=fixture('C4')
    w[2]['p']=[-x for x in w[0]['p']];w[3]['p']=[-x for x in w[1]['p']]
    z=read(w)
    assert z['P']==0 and z['M0'] is None and z['M2']==(0,0)
    return dict(local_amplitudes=facts,gauge_tests=2,odd_exchange=True,singular_polynomial_read=True)
if __name__=='__main__':
    import sys
    if len(sys.argv)>1:print(json.dumps(encode(read(fixture(sys.argv[1])))))
    else:print(json.dumps(basic()))
