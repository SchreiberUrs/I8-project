"""Off-shell base divergence at the ordinary charged-gravitino conversion."""
from fractions import Fraction as Q
from collections import defaultdict
import ghost_rarita_reduction as gr
import hard_raw_line as raw
from hard_flux_contact import tensor
s,ct,B,r,gm=gr.s,gr.ct,gr.B,gr.r,gr.gm

def current(P,h,R,src):
    L=tuple(a-b for a,b in zip(R,h)); G=tuple(P.items());H=raw.sparse(h);K=raw.sparse(R)
    x=raw.lin({src:Q(1)},K,lambda a,j:raw.mcol(G,a,j,False))
    x=s.add((1,x),(1,raw.lin({src:Q(1)},H,lambda a,j:raw.mcol(G,a,j,True))))
    return gr.div(L,x) # four times the incoming J divergence

def charges(P,R,src):
    u=gr.tensor(P)
    if src>0:
        C={src:Q(1)}; f=ct.exterior(gm.formvec(R),C);em=gm.ins(R,f)
        return s.add(*((1,ct.gamma(ct.ins(v,em),z)) for v,z in u.items()))
    H={src:Q(1)};delta,_=gr.pf.bp.gauge_defects(H,R)
    E=defaultdict(Q)
    for a,b,c in tensor(src):E[a,b]+=gm.sq(R)*c
    for i,c in enumerate(R):
        for j,d in delta.items():E[i,j]-=c*d;E[j,i]-=c*d
    return s.add(*((c,ct.gamma({1<<a:1},u.get(r.dual(b),{}))) for (a,b),c in E.items() if c))

def main():
    from collections import Counter
    ratios=[Counter(),Counter()]
    for ori,axis in ((0,0),(1,2)):
        hs,states,_=raw.hc.row(0,ori,axis);j=9-ori;h=hs[j]+(0,)*6;P=states[j][1]
        for R in ((2,-1,3,0,4,1,2,-3,4,-2,3),(-2,0,2,-3,1,3,-1,2,-2,4,1)):
            R=tuple(map(Q,R))
            for src in gr.pf.bp.allC+gr.pf.bp.allH:
                x=current(P,h,R,src); y=charges(P,R,src)
                if x or y:
                    assert y and x,(src,x,y)
                    a=next(iter(y));q=Q(x.get(a,0),y[a]);assert x==s.add((q,y)),(src,x,y)
                    ratios[int(src<0)][q]+=1
    print("form and metric coefficients in four times divergence",*ratios,flush=True)
if __name__=="__main__":main()
