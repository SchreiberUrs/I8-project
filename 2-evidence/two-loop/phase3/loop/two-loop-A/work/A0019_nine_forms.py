"""Nine-field-strength boundary on the real screened ten-wave packet.

Five field strengths and five extra positive derivatives enter an
eleven-volume times a two-form inner product. Four other field strengths
and six extra derivatives enter two inner products. All external labels
are ultimately Bose-summed. The charged stress is replaced by the
one-neutral CS form current for this separate action species.
"""
import ast
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations,permutations
from pathlib import Path
from random import Random
from time import perf_counter
import gzip,json,sys
import physical_gravitino_cut
import numpy as np
from A0012_onepoint_upper import chart,vp
from A0012_top_waves import form,G
from A0012_boson_response import exterior,raised,cs_source,inner,lower
from A0019_eleven_volume import vec,blade,interior,wedge,sign
from A0019_metric_parent import EPS,SIGN,PERMS,residue
from A0013_angular_transfer import controls

ROOT=Path(__file__).resolve().parent
def weight(mask):return (mask&31).bit_count()-((mask>>5)&31).bit_count()
def mon(mask):return [i for i in range(11) if mask>>i&1]
def pack_values(p,external=None):
    controls()
    H,A,allp=chart();h=np.array(H,dtype=np.int64);pts=h[:8,:4]
    f,sw=vp.load_public() if external is None else external
    pol=np.array([z[2] for z in f],dtype=np.int64)
    ff=np.zeros((len(f),8,4,4),dtype=np.int64)
    for a,b,c,d in EPS:ff[:,:,c,d]+=SIGN[a,b,c,d]*pts[None,:,a]*pol[:,:,b]
    e=np.einsum('fiab,ja,kb->fijk',ff,pts,pts)%p
    pair=np.zeros((len(f),8,8),dtype=np.int64)
    for a,b,c,d in EPS:pair+=SIGN[a,b,c,d]*ff[:,:,a,b,None]*ff[:,None,:,c,d]
    pair%=p
    cc=json.loads((ROOT/'A0012-onepoint-contact.json').read_bytes())['charged']
    # K[orientation/axis,merged,polarization basis,first and second
    # unmerged momenta] supplies the positive side of the volume.
    K=np.zeros((8,8,4,8,8),dtype=np.int64)
    L=np.zeros((8,8,8,4,8),dtype=np.int64)
    chart_cs={}
    weights=[]
    neutral={}
    for i in range(8):
        for t in range(4):
            a=tuple(int(j==t) for j in range(5))
            c=form(H[i],a)[1][1]
            neutral[i,t]=wedge(blade(vec(H[i])),c)
    for oa in range(8):
        o=oa//4;b=8+o;s=9-o
        cplus={int(k):Q(v) for k,v in cc[oa]['charged_C']}
        fplus=exterior(raised(allp[b]),cplus)
        cvar={int(k):Q(v) for k,v in cc[oa]['physical']['C'] if weight(int(k))==-1}
        fy=wedge(blade(vec(H[s])),cvar)
        score=residue(cc[oa]['trace_over_lift_volume'],p)
        # Two metric inner products on pairs of neutral strengths give
        # p_X[4]^2 p_Y[4]^2. The volume loses one additional e^5 to p_X.
        score=score*int(h[b,4])**3*int(h[s,4])**2%p
        weights.append(score)
        for m in range(8):
            pm=[u+v for u,v in zip(allp[b],allp[m])]
            pl=[u+v for u,v in zip(H[b],H[m])]
            sq=2*sum(q*z for q,z in zip(allp[b][5:10],H[m]))
            for t in range(4):
                fx=neutral[m,t]
                cs={k:-v/sq for k,v in cs_source(fx,fplus).items() if weight(k)==2}
                assert all((k>>10)&1 for k in cs)
                chart_cs[oa,m,t]={k:residue(v,p) for k,v in cs.items()}
                four=wedge(blade(vec(pl)),cs)
                for a,b1 in combinations(range(8),2):
                    pos=wedge(blade(vec(H[a])),blade(vec(H[b1])))
                    val=wedge(four,pos).get(31|(1<<10),0)
                    K[oa,m,t,a,b1]=residue(val,p);K[oa,m,t,b1,a]=-K[oa,m,t,a,b1]
                for j in range(8):
                    leg=interior(vec(H[j]),fy)
                    for omitted in range(8):
                        marked=vec([u+v for u,v in zip(H[b],H[omitted])])
                        g=inner(leg,lower(interior(marked,fx)))
                        L[oa,omitted,m,t,j]=residue(g,p)
    # Independent full upper packet check on every charged-plus-neutral
    # CS form current (including absent ones).
    tests=0
    if external is None:
        with gzip.open(ROOT/'A0012-upper-payload-231.jsonl.gz','rt') as stream:
            for line in stream:
                fidx,o,axis,co,bos,sp=json.loads(line)
                oa=4*o+axis
                actual=[{} for m in range(8)]
                for mask,(tag,val,z) in bos:
                    if tag!='C' or mask.bit_count()!=1:continue
                    actual[mask.bit_length()-1]={k:residue(val,p)*v%p for k,v in z if weight(k)==2 and residue(val,p)*v%p}
                for m in range(8):
                    got=Counter()
                    for t in range(4):
                        for k,v in chart_cs[oa,m,t].items():got[k]+=int(pol[fidx,m,t])*v
                    assert actual[m]=={k:v%p for k,v in got.items() if v%p}
                    tests+=1
    kval=np.einsum('fmt,omtab->ofmab',pol,K)%p
    lval=np.einsum('fit,omitj->ofmij',pol,L)%p
    return e,pair,kval,lval,np.array(weights,dtype=np.int64),[int(v) for v in sw],tests


def recipe(seed):
    # Slots 0,1,2,3 are the neutrals in the five-strength volume
    # factor. Slots 4,5,6 are in the four-strength metric factor.
    rng=Random(seed)
    u,v=rng.choices((0,1,4,5,6),k=2)
    j=rng.choice((0,1,2,3,5,6))
    a,b=rng.choices((0,1,2,3),k=2)
    return u,v,j,a,b


def evaluate(z,x,p):
    e,d,K,L,weights,sw,tests=z
    u,v,j,a,b=x
    results=np.zeros(len(sw),dtype=np.int64)
    for m in range(8):
        controls()
        rows=np.array([i for i in range(8) if i!=m])[PERMS].T
        for off in range(0,len(PERMS),192):
            I=rows[:,off:off+192]
            val=d[:,I[0],I[1]].copy()
            for i,y,t in ((2,u,3),(3,v,2),(5,a,6),(6,b,5)):
                val=val*e[:,I[i],I[y],I[t]]%p
            q=np.zeros_like(val)
            for oa,g in enumerate(weights):
                q+=g*(K[oa,:,m][:,I[0],I[1]]*L[oa,:,m][:,I[4],I[j]]%p)
            results=(results+(val*(q%p)%p).sum(axis=1))%p
    return results,int(np.dot(np.array([v%p for v in sw],dtype=np.int64),results)%p)


def main():
    p=int(sys.argv[1]) if len(sys.argv)>1 else 1009
    first=int(sys.argv[2]) if len(sys.argv)>2 else 0
    count=int(sys.argv[3]) if len(sys.argv)>3 else 16
    t=perf_counter();z=pack_values(p)
    ready=perf_counter();rows=[]
    for seed in range(first,first+count):
        x=recipe(seed);r,v=evaluate(z,x,p)
        rows.append(dict(seed=seed,recipe=x,value=v,nonzero_fixtures=int(np.count_nonzero(r))))
        if v:break
    print(json.dumps(dict(prime=p,rows=rows,all_cs_comparisons=z[-1],prepare_seconds=ready-t,seconds=perf_counter()-t,
       convention='common eleven-volume orientation and exterior inner product factors stripped'),indent=2))
if __name__=='__main__':main()
