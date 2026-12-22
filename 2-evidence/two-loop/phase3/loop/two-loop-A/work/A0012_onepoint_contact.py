"""Actual screened B10 adjoint of the hard-point upper. On every charged
spin leaf retain the physical free H/C variation; all other leaves are gauge."""
from A0012_onepoint_upper import *
from A0012_cut_bridge import interior,sympair,sym,combine,sdot,lspin,rspin
from A0012_physical_kernels import to_int
def screen(p,n,st):
    parity,delta=G['charge'](sparse(p),{0:1},st);pv=sparse(p);ns={i+5:x for i,x in enumerate(n) if x}
    assert sdot(pv,ns)==1
    if parity:
        l=rspin(ns,delta);psi=combine((1,delta),(-1,lspin(pv,l)))
        return {'S':psi},{'susy':l}
    hh,C=delta;hh={k:w for k,w in hh.items() if k[0]<=k[1]}
    t=sympair(ns,hh);xi=combine((1,t),(-sdot(ns,t)/2,pv));la=interior(ns,C)
    hh=combine((1,hh),(-2,sym(pv,xi)));C=combine((1,C),(-1,G['formwed_vec'](pv,la)))
    return {'H':hh,'C':C},{'diff':xi,'form':la}
def sector(P,H,V,ori,axis):
    _,top=states(H,ori,axis);A=8+ori;S=9-ori
    n=slot_n(H[S],H[S],H[S])
    _,(_,sp)=moved(top[S],H[S],n,V[S],Q(1))
    _,(_,bs)=moved(top[A],H[A],slot_n(H[A],H[A],H[A]),V[A],Q(1))
    ph,ghost=screen(P[S],n,(1,sp))
    p0=tuple(H[S])+(0,)*6
    zero,_=screen(p0,n,top[S]);assert not any(zero.values())
    return bs,ph,ghost
def test_wave(P,ph):
    pv=sparse(P)
    for tags,z in ph.items():
        if tags=='H':
            hh={(i,j):v for (a,b),v in z.items() for i,j in ((a,b),(b,a))}
            assert not any(sum(P[G['dual'](i)]*hh.get((i,j),0) for i in range(11)) for j in range(11))
            assert sum(hh.get((i,G['dual'](i)),0) for i in range(11))==0
        if tags=='C':assert not interior(pv,z)
def run():
    H,V,P=chart();data=[];dets=json.loads((TRACK/'work/A0012-charged-volume.json').read_bytes())['0']
    for ori in (0,1):
        for a in range(4):
            bs,ph,g=sector(P,H,V,ori,a);test_wave(P[9-ori],ph)
            m=Q((-1)**ori,8)/Q(dets[4*ori+a][0]);z={}
            for tag,t in ph.items():
                z[tag]=[[str(k),str(v)] for k,v in sorted(t.items())]
            data.append(dict(orientation=ori,axis=a,trace_over_lift_volume=str(m),charged_C=[[str(k),str(v)] for k,v in sorted(bs.items())],physical=z,gauge_sizes={k:len(v) for k,v in g.items()}))
    return dict(charged=data,process='multiply by the actual 231 integer neutral tensor weights and the common Gate A2 stripped-unit normalization; dressed terms involve lower actions only.')
if __name__=='__main__':print(json.dumps(run(),indent=2))

