"""Polynomial and pole controls for the two-chart weight-one comparison."""
from rank_three_angular_potential import *
from rank_three_angular_contact import Sample
from fractions import Fraction as Q
from itertools import combinations
from hashlib import sha256
import json,sys
def exact_controls():
    P=[(0,2,6),(1,3,5),(2,0,6),(3,0,4),(4,3,6)];D=(0,2);L=(5,6,7)
    ref=sector(*geom(0,0,1,Q(1,2),0),P,D,L,'alt',Q(1,2))/2
    print('alternate pole residue',ref,flush=True);out=[]
    for x in (1,2,3):
        a=[]
        for j in (1,2,3):
            s=Q(j*j,2);K,C=geom(0,0,x,s);y=sector(K,C,P,D,L,'alt',s);z=sector(K,C,P,D,L,'main',s);assert y*s==ref
            a.append(z)
        assert len(set(a))==1;out.append(a[0])
    y=sector(*geom(0,0,0,Q(0),split=1),P,D,L,'main',Q(0));assert y==3*out[0]-3*out[1]+out[2]
    print('one-projector potential split-node constants',list(map(str,out)),'target',y,flush=True)
    # A gauge-invariant test with ten linearized strengths and ten additional momenta.
    args=([7,9,8,9,3,8,8,9],[7,4],[2,6,0,4,7,5,3,1]);r=Sample(83,2,0,Q(0),1,0).read(*args,'main')
    vals=[]
    for x in (1,2,3):
        z=Sample(83,2,x,Q(1,2),1,0);v=z.read(*args,'main');vals.append(v)
        z=Sample(83,2,x,Q(2),1,1009);v0=z.read(*args,'main');assert v0==v.numerator*pow(v.denominator,-1,1009)%1009
    assert 3*vals[0]-3*vals[1]+vals[2]==r
    print('D10F10 split constants',list(map(str,vals)),'exact target',r,flush=True)
    return dict(potential_row=0,axis=0,alternate_pole_residue=str(ref),main_at_splits=list(map(str,out)),potential_target=str(y),strength_row=83,strength_axis=2,strength_nodes=list(map(str,vals)),strength_target=str(r))
def tunetest():
    rng=Random(73101)
    for row in (0,26,54,83,111,161,194,226):
        L,Ks=RULE['support'][row]
        for j in range(4):
            s0=Q(1,2);s1=Q(2);K,C=geom(row,j,1,s0);K1,C1=geom(row,j,1,s1);J=[ivec(K[8],c) for c in C[:8]]
            choices=[[(a,b) for a,b in combinations(range(8),2) if ivec(K[b],ivec(K[a],g))] for g in J]
            for it in range(130):
                ix=list(range(8));rng.shuffle(ix)
                if not all(choices[i] for i in ix[:5]):continue
                P=[(i,*rng.choice(choices[i])) for i in ix[:5]];D=rng.sample(range(8),2);tail=ix[5:];m=rng.choice((1,2,3,4))
                v=sector(K,C,P,D,tail,'main',s0,m)
                if v and v!=sector(K1,C1,P,D,tail,'main',s1,m):
                    print('two-projector',row,j,P,D,tail,m,flush=True);return
    print('no varying main for these strict potential contractions',flush=True)
if __name__=='__main__':
    if '--search' in sys.argv:tunetest()
    else:
        obj=exact_controls()
        if '--save' in sys.argv:
            obj['sites_sha256']=sha256((hc.HERE/'rank-three-angular-sites.json').read_bytes()).hexdigest()
            (hc.HERE/'rank-three-angular-controls.json').write_text(json.dumps(obj,indent=2)+'\n',encoding='ascii')

