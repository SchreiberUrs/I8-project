from one_center_controls import *
import rank_three_angular_fields as f
from rank_three_angular_contact import Sample
from rank_three_angular_fields import sums
def inspect():
    print('frame',f.ADAPTED,f.u,f.ell,flush=True)
    cen=centered()['old'][4];hs=vertices(cen);sz=[i for i,n in enumerate(PAT) for _ in range(n)];p=1009
    rng=Random(19347);vpool=[U,(1,0,0,0),(0,0,1,0),(0,2,0,3),(1,2,1,3),(1,-2,2,-3)]
    reps=[rng.choice(vpool) for _ in range(6)];k=sum(reps[i]!=U for i in sz)
    kb,ks,ca,cb,*norm=at(Q(0),0,0);args=([7,9,8,9,3,8,8,9],[7,4],[2,6,0,4,7,5,3,1])
    def eig(c):
        zero,plus=charge(c);return [sums((1,c),(-1,zero),(-1,plus)),zero,plus]
    aa,bb=eig(ca),eig(cb)
    for t in (1,2,3):
        h0=[lin(h,sp(ELL,h)*(t-1),U) for h in hs];g=Sample.__new__(Sample);g.M={};g.p=p;g.s=0;g.K=[pad(h0[i]) for i in sz]+[kb,ks]
        g.ff=[wedge(h,hc.form(h[:5],reps[i]+(0,))) for h,i in zip(g.K,sz)]
        def v(a,b):
            g.hard=[[wedge(kb,a),{}],[{},wedge(ks,b)]]
            return g.read(*args,'main')
        actual={h:sum(v(a,b) for i,a in enumerate(aa) for j,b in enumerate(bb) if i+j==h+2)%p for h in range(-2,3)}
        if t==1:base=actual
        print('t',t,'k',k,'full',v(ca,cb),'actual',actual,'expected',{h:c*pow(t,k-h,p)%p for h,c in base.items()},flush=True)
if __name__=='__main__':inspect()
