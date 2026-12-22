"""Direct projected-minus-plane difference from the first evanescent CFF numerator."""
from collections import defaultdict
from fractions import Fraction as Q
import argparse
import json
from B20_cs_volume import WORK,denominator,tangential,moment
from B20_projectors import record
from A0005_form_theta import K,L,Z,X,Y,T,a,b,const


def difference():
    # In the projected rule the CS loop momenta are barred. In the plane rule
    # the CS contractions use the whole Gram entries. Maxwell uses the same
    # full K,L,Z in both. The complementary covariance has dimension -2eps.
    delta={(1,0,0):2*L,(0,1,0):2*K,(0,0,1):-4*Z,
           (1,1,0):const(2),(0,0,2):const(-2)}
    gram=delta.copy()
    gram[1,0,0]-=2*Y**2;gram[0,1,0]-=2*X**2;gram[0,0,1]+=4*X*Y
    mixed=delta.copy()
    mixed[0,1,0]+=2*T*X;mixed[1,0,0]-=2*T*Y;mixed[0,0,1]+=2*T*(X-Y)
    s={k:1680*a**2*delta[k]+560*K*T**2*gram[k] for k in delta}
    d={k:1680*a*b*mixed[k]+560*(a+b)*T**2*gram[k] for k in delta}
    return s,d


def integrate(terms,distinct):
    packets=defaultdict(Q);faces=0
    den={i:denominator(distinct,20-i) for i in {k[-1] for p in terms.values() for k in p}}
    for add,poly in terms.items():
        for (k,l,m,x,y,t),coef in poly.items():
            for base,ix,iy,v in den[t]:
                actual=(base[0]-k,base[1]-l,base[2]-m)
                if min(actual)<=0:faces+=1;continue
                for cov,w in tangential(x+ix,y+iy):
                    uv=tuple(i+j for i,j in zip(cov,add))
                    packets[actual+uv]+=v*w*coef
    nz=[(k,v) for k,v in packets.items() if v]
    return sum((v*moment(*k) for k,v in nz),Q()),len(nz),faces


def calculate():
    same,distinct=difference()
    v,vs,fs=integrate(same,False);w,ws,fw=integrate(distinct,True)
    folded=-(v+w)/2
    reference=json.loads((WORK/'B20-projected-cs.json').read_bytes())
    assert [v,w,folded]==[Q(x) for x in reference['finite_projected_minus_plane']]
    return dict(direct_projected_minus_plane=list(map(str,(v,w,folded))),
                nonzero_moments=[vs,ws],vanishing_collapsed_chains=[fs,fw],
                evanescent_numerator='Barred Gram squared area minus full area = -U L-V K+2 W Z+UV-W^2. With complementary rank tau=-2eps, the linear epsilon moments send (U,V,W,UV-W^2) to (-2K11,-2K22,-2K12,2 det K). The shifted and three-vector Grams follow by transversality of p.',
                reference='Independent three-prescription computation with fixed 11-dimensional CS sources and varied Maxwell loop dimension.')


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--verify',action='store_true');args=parser.parse_args()
    result=calculate();record('B20-cs-evanescent',result,args.verify);print(result)

