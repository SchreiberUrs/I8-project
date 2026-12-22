"""Check the two labelled tables against conditioned phases and physical endpoint rows."""
from collections import defaultdict
from fractions import Fraction as Q
from hashlib import sha256
from itertools import permutations
import json
import hard_phase as hp
import hard_pauli as pa
sf,pf,s,r,ct,B=hp.sf,hp.pf,hp.s,hp.r,hp.ct,hp.B
HERE=pf.HERE


def table(tag):
    D=json.loads((HERE/("hard-first-"+tag+".json")).read_text(encoding="utf-8"))
    assert D["completed"]==120
    return {(i,j):Q(c) for i,j,c in D["components"]}


def rs_column(h,slots,dirs,order,src):
    i=8; c=order.index(i); L,R=order[:c],order[c+1:]
    u,v=len(L),len(R); kC=Q(h[i][4])
    ext=pf.screen(pf.move(slots[i][1],h[i]+(0,)*6,-1,False),False)
    X=sf.coordinates(ext,False,1); V=hp.blocks(h,dirs)
    base=tuple(Q(j==4) for j in range(11))
    Z=pf.screen(pf.bp.filt.prop(base,{src:Q(1)}),True)
    Z=hp.neutral(sf.coordinates(Z,True,1),R,V)
    powers=defaultdict(lambda:defaultdict(Q)); outputs={}
    for tl,tr,mean,sgn in ((0,1,hp.mean(h,L,True),1),(1,0,hp.mean(h,R,False),-1)):
        Y=sf.coordinates(hp.cross(mean),False,1)
        for x,xc in X.items():
            for y,yc in Y.items():
                n=y.bit_count()//2
                for b,bc in Z.items():
                    term=hp.slot(x,y,b)
                    if term is None: continue
                    a,sg,nl,nr,common=term
                    l=u-2-n+nl+(a.bit_count()+1)//2
                    rr=v+2-n+nr-(b.bit_count()+1)//2+1 # incoming D(k_R e)
                    co=-Q(8**4,1024*hp.factorial(u)*hp.factorial(v))*kC**(4+common-n+l+rr)
                    co*=(-kC)**(-((x.bit_count()+1)//2))*(-1)**(l%2)*sgn*sg
                    if a not in outputs:
                        out=sf.to_state(hp.neutral({a:Q(1)},L,V),1)
                        outputs[a]={j:z for j,z in out.items() if 5<=j//32<9 and (j%32)&16}
                    for j,z in outputs[a].items():
                        powers[j][v+l+tl,u+rr+tr]+=co*xc*yc*bc*z
    return r.clean({j:hp.beta_integral(p) for j,p in powers.items()})


def check():
    h,slots,_=hp.hc.row(0,0,0); dirs=hp.hc.fixtures()[0][1][2]
    M=table("marked"); A=table("rarita")
    calc={}
    for o in permutations(pa.D):
        powers=defaultdict(lambda:defaultdict(Q))
        for j,(u,v),c in hp.physical(h,slots,dirs,o,14):
            powers[j][u,v+1]+=h[9][4]*c
        vals=r.clean({j:hp.beta_integral(z) for j,z in powers.items()})
        calc=s.add((1,calc),(1,vals))
    for i in range(4):
        for j in range(4):
            k=32*(5+i)+16+(1<<j)
            assert calc.get(k,0)==M.get((k,464),0)
    print("full marked column, selected screen",sorted(calc.items()),flush=True)
    for src in (0,1,34,66):
        z={}
        for o in permutations(pa.A):
            z=s.add((1,z),(1,rs_column(h,slots,dirs,o,src)))
        T={j:c for (j,k),c in A.items() if k==src and 5<=j//32<9 and (j%32)&16}
        assert z==T,(src,z,T)
        print("source",src,"verified RS entries",len(z),"sample",list(sorted(z.items()))[:2],flush=True)


if __name__=="__main__":
    assert sha256((HERE/"hard_phase.py").read_bytes()).hexdigest()=="a85017b3cf82680cb39ce1e31333dd14c301d84934a17a100474bad3d72dfcb6"
    check()

