"""Fixed-H9 chart for the actual hard row, without a hard or radial limit.
The neutral eight are unshifted. Only individually charged currents propagate.
"""
from A0012_closed_shears import *
import A0012_spin_response as SR
import A0012_boson_response as BR
from A0012_rigid_compensation import compensated
from A0012_top_waves import moved
from A0012_nine_plane import sumat
from itertools import combinations
from time import perf_counter
@cache
def ray():
    h,_,_=hdata();d=[tuple(p) for p in h]
    subs=[sumat(d,u) for n in range(1,8) for u in combinations(range(8),n)]
    candidates=[]
    for t in product(range(-8,9),repeat=3):
        a,b,c=t
        f=-(4*a+2*b+2*c)
        if f%3:continue
        w=(a,b,c,f//3,0);v=dot(w,R)
        if v and all(dot(w,p) for p in subs):candidates.append((max(map(abs,w)),abs(v),w))
    assert candidates
    u=min(candidates)[2];v=scale(Q(1,dot(u,R)),u)
    assert dot(v,h[8])==dot(v,h[9])==0 and dot(v,R)==1
    return v
from itertools import product
def chart(x=0,angular=0,radius=1):
    h=center();v=scale(radius,ray());V=[(0,)*5]*8+[v,scale(-1,v)]
    p=[tuple(hh)+tuple(vv)+(0,) for hh,vv in zip(h,V)];return h,V,p
def fixed(P):
    return all(dot(R,p[5:10])==p[4] and not p[10] for p in P)
def read(row=0):
    t=perf_counter();H,V,P=chart();fs,w=vp.load_public()
    assert fixed(P) and add(*P)==(0,)*11
    assert all(SR.selfdot(p)==0 for p in P) and qmatrix([list(p) for p in P]).rank()==5
    masses={};ctr=Counter()
    for a in (8,9):
        for n in range(1,9):
            sets=list(combinations(range(8),n))
            for s in sets:
                p=add(P[a],*(P[i] for i in s));pp=SR.selfdot(p)
                assert bool(pp)==(n<8);ctr[n]+=bool(pp)
                if n<8:masses.setdefault(str(pp),0);masses[str(pp)]+=1
    close=Counter();bad=[]
    for i in range(8):
        st=form(H[i],tuple(fs[row][2][i])+(0,));compensated(P[i],st);close['Cminus']+=1
    for ori in (0,1):
        for a in range(4):
            _,top=states(H,ori,a)
            for i,st in top.items():
                n=slot_n(H[i],H[i],H[i]);p,(tag,f)=moved(st,H[i],n,V[i],Q(1))
                assert p==sparse(P[i])
                if tag=='C':
                    compensated(P[i],(0,({},f)));close['Cplus']+=1
                else:
                    assert tag=='psi' or tag=='S' or isinstance(f,dict)
                    spin=(1,f)
                    try:compensated(P[i],spin)
                    except AssertionError:bad.append([ori,a,i])
    assert len(bad)==8
    SR.chart=BR.chart=chart
    spin=SR.calc(row,0,0);bos=BR.full(row,0,0,7)
    return dict(shear=list(map(str,ray())),momenta_rank=5,proper_single_charge_units=sum(ctr.values()),mass_histogram=masses,
      singles_rigid_gauge=dict(close),nonclosed_spin_cases=bad,spin=spin,boson=bos,
      mixed_Euler_minimum_weight_by_remaining_neutrals=[19+2-3-2*n for n in range(9)],
      elapsed=perf_counter()-t)
if __name__=='__main__':print(json.dumps(read(),indent=2))

