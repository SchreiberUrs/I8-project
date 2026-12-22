"""One exact two-routing integrand of the bare screened upper, with both charges and all exchange indices."""
from collections import Counter,defaultdict
from fractions import Fraction as Q
from functools import cache
from itertools import combinations,permutations,product
from math import lcm,prod,factorial
from hashlib import sha256
from time import perf_counter
import argparse
import json
import numpy as np
from B19_upper_pairs import WORK,DUAL,G,ZERO,add,sc,dot,slash,blade,sg,data,det,mat,strength,publish

N=(-1,-2,-3,-5,-1,0,0,0,0,1,0)
ROUTING=[(2,-1,3,2,1,1,2,3,4,1,5),(3,4,2,-5,2,1,1,2,-2,5,0)]
BASIS=list(combinations(range(11),3))
DUAL_FORM=[(BASIS.index(tuple(sorted(DUAL[i] for i in a))),sg(tuple(DUAL[i] for i in a))) for a in BASIS]
def denominator(v):return 48*dot(v,v)-3*dot(v,N)**2+16*v[10]**2

def compute():
    H,fixtures,ws,ps,neutral,ch=data()
    pair=json.loads((WORK/'B19-upper-pairs.json').read_bytes())
    L=np.array(pair['columns']).T;R=np.array(pair['covectors'])
    s={tuple(map(int,k.split(','))):v for k,v in pair['signed_pair_scalars'].items()}
    l,r=ROUTING
    mom=[(0,)*11]
    for v in ps:mom.extend([add(p,v) for p in mom])
    assert len(mom)==1024 and mom[-1]==mom[0] and all(dot(v,N)==0 and not v[10] for v in ps)
    dirs=[[add(w,v) for v in mom] for w in ROUTING];ds=[[denominator(w) for w in rr] for rr in dirs]
    middle=[[(dirs[b][m][4],ds[b][m]) for m in range(1024)] for b in (0,1)]
    assert all(all(rr) for rr in ds)
    rad=add(l,sc(-1,r));dr=denominator(rad);assert dr
    def create_vertex(a):
        return mat(strength(rad,{a:1}))
    end=np.array([create_vertex(a) for a in BASIS])
    sources=[[v[0][c] for v in ch] for c in (0,1)]
    # Cache by the actual vector and route, merging coincident subset momenta.
    @cache
    def wave(b,v):
        p=add(ROUTING[b],v);M=slash(p);return R@M,M@L
    def vertex(c,out,inc):
        row=wout=wave(*out)[0]
        col=wave(*inc)[1]
        # Per coefficient this product is a linear combination over 32x32, with checked int64 headroom.
        bound=lambda mat:int(np.max(np.abs(mat)))
        X=end if c<0 else np.array(sources[c])
        assert 1024*bound(X)*bound(row)*bound(col)<2**63
        return ((row@X)@col).reshape((len(X),64)).T.copy()
    L0=vertex(-1,(0,mom[0]),(1,mom[0]))
    EL=L0[:,[j for j,sgn in DUAL_FORM]]*np.array([sgn for j,sgn in DUAL_FORM])
    @cache
    def crossing(v):
        # Incoming internal momentum at R is -rad. Lambda^3 projector includes the Witt blade signs.
        x=-vertex(-1,(1,v),(0,v))
        assert 165*int(abs(EL).max())*int(abs(x).max())<2**63
        return EL@x.T
    @cache
    def charged(b,v,c):
        dx=add(v,ps[c+8])
        return vertex(c,(b,dx),(b,v))
    def compute_layout(seq,weight,layout):
        prior=0;route=0;den=1;num=weight
        first=8*seq[0][0]+seq[-1][1]
        sx=None;values=[None,None]
        for t,(k,(i,j)) in enumerate(zip(layout,seq)):
            # A separator is followed by the ordered passive pair i,j.
            before=8*i+seq[t-1][1]
            if k==-1:pass
            elif k==-2:
                sx=int(crossing(mom[prior])[first,before]);route=1
                if not sx:return None
            else:
                values[k]=charged(route,mom[prior],k)[before];prior|=1<<(8+k)
            den*=ds[route][prior]
            prior|=1<<i;w,d=middle[route][prior];num*=w;den*=d
            prior|=1<<j;den*=ds[route][prior]
        assert prior==1023 and sx is not None and all(q is not None for q in values)
        return den,num*sx,values
    bc=Counter();valid=Counter();sums={};example=None
    for m in pair['signed_matchings']:
        weight=int(m['weight'])
        if not weight:continue
        for p in permutations(m['pairs']):
            for e in product((0,1),repeat=4):
                seq=tuple(tuple(x[::-1] if z else x) for x,z in zip(p,e))
                w=weight*prod(s[i,j] for i,j in seq)
                for endorder in permutations((-2,0,1)):
                    layout=(-1,)+endorder;tag=layout.index(-2);bc[tag]+=1
                    res=compute_layout(seq,w,layout)
                    if not res:continue
                    d,z,src=res
                    if d<0:d=-d;z=-z
                    if not any(a and b for a,b in zip(*src)):continue
                    valid[tag]+=1
                    if d not in sums:sums[d]=[0]*8
                    sums[d]=[q+z*int(a)*int(b) for q,a,b in zip(sums[d],*src)]
                    if example is None:
                        oa=next(c for c,(a,b) in enumerate(zip(*src)) if a and b)
                        for ix,(fx,amp) in enumerate(zip(fixtures,ws)):
                            if not amp:continue
                            raww=prod(det(H[i],fx[2][i],H[j],fx[2][j]) for i,j in seq)
                            if raww:break
                        assert raww
                        example=dict(pairs=seq,layout=layout,fixture=ix,orientation_axis=oa,
                                     raw_numerator=str(z//weight*raww*int(src[0][oa])*int(src[1][oa])),raw_denominator=str(d))
    common=lcm(*sums) if sums else 1
    total=[sum(v[k]*(common//d) for d,v in sums.items()) for k in range(8)]
    norms=[Q(22**8*48**13,12**12*dr*prod(elem[1])) for elem in ch]
    actual=[Q(z,common)*n for z,n in zip(total,norms)]
    joint=sum(z*e[2] for z,e in zip(actual,ch))
    if example is not None:
        from B8_nine_plane_d9 import fmpz_mat
        def M(z):return fmpz_mat(z.tolist())
        oa=example['orientation_axis'];fx=fixtures[example['fixture']]
        F=[sum((v*m for v,m in zip(fx[2][i],nn)),ZERO.copy()) for i,nn in enumerate(neutral)]+ch[oa][0]
        # A literal uncontracted 32-spinor product over the 165 free three-form states.
        # Leave each exchanged vertex open between independently multiplied arcs.
        offset=0;seg=0;segments=[None,None];chain=M(np.eye(32,dtype=np.int64));d0=1
        for k,(i,j) in zip(example['layout'],example['pairs']):
            if k==-2:segments[0]=chain;seg=1;chain=M(np.eye(32,dtype=np.int64))
            if k>=0:
                chain=M(F[8+k])*M(slash(dirs[seg][offset]))*chain;d0*=ds[seg][offset];offset|=1<<(8+k)
            for z in (i,j):
                chain=M(F[z])*M(slash(dirs[seg][offset]))*chain;d0*=ds[seg][offset];offset|=1<<z
            # The last free numerator in an arc is on the incoming side of the next endpoint.
            idx=example['layout'].index(k)
            if idx==3 or example['layout'][idx+1]==-2:
                chain=M(slash(dirs[seg][offset]))*chain;d0*=ds[seg][offset]
        segments[1]=chain;tot=0
        for t,(j,sign) in enumerate(DUAL_FORM):
            y=M(end[t])*segments[1]*M(-sign*end[j])*segments[0]
            tot+=sum(int(y[k,k]) for k in range(32))
        assert Q(tot,d0)==Q(int(example['raw_numerator']),int(example['raw_denominator'])),(tot,d0,example)
        example['literal_polarizations']=165
    return dict(external_momenta_22x=ps,routings_in_scaled_units=ROUTING,compact_normal=N,
         inverse_metric_source=['1/8','1/3'],all_oriented_before_saturation=11*factorial(10),
         saturated_orderings_before_signed_zeros=6*factorial(8),after_signed_zeros=dict(bc),
         nonzero_orderings_by_first_arc_pair_count=dict(valid),distinct_nonzero_denominators=len(sums),
         example=example,per_orientation_in_scaled_units=list(map(str,actual)),signed_sum_in_scaled_units=str(joint),
         signed_sum_at_k_over_22_l_over_22=str(22**2*joint),
         normalization='one oriented labelled spinor-ghost cycle, two FP-flux endpoints and free C exchange; all 12 flux factors 1/12, Wick-source free denominators, no common graph factor or loop measure')

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--verify',action='store_true');arg=p.parse_args()
    t=perf_counter();res=compute();publish('B19-upper-ghost.json',res,arg.verify)
    v=Q(res['signed_sum_in_scaled_units']);print(res['after_signed_zeros'],res['nonzero_orderings_by_first_arc_pair_count'],res['distinct_nonzero_denominators'],len(str(v)),float(v),round(perf_counter()-t,2))
