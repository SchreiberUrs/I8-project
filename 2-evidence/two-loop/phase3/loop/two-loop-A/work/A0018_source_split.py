"""Split the entire published A12 upper tensor at a noncharacteristic time axis.

All encoded coefficients are checked and rebuilt, with their original signs.
The normalized graph covector is separately evaluated by the A18 detector
replay. Counts concern the upper and its actual nonzero single-charge returns.
"""
from collections import Counter,defaultdict
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import gzip
import json
from A0012_top_waves import form,vp
from A0012_nine_plane import hdata
from A0016_geometry import rref,kernel

WORK=Path(__file__).resolve().parent
T=10
TB=1<<T


def covector_rows(wave,tag):
    rows=defaultdict(lambda:[0]*11)
    for i,x in wave:
        if tag=='C':
            s=i
            k=0
            while s:
                bit=s&-s
                rows[i^bit][bit.bit_length()-1]+=(-1)**k*x
                k+=1;s^=bit
        else:
            rows[i%32][i//32]+=x
    return list(rows.values())


def extend(base,rows):
    return rref(base+rows,11)[0]


def split(tag,items):
    spatial={}
    mult={}
    for i,x in items:
        if tag=='C':
            assert i.bit_count()==3
            if i&TB:mult[i^TB]=x
            else:spatial[i]=x
        elif tag=='S':
            a,spin=divmod(i,32)
            assert a<=10
            if a==T:mult[spin]=x
            else:spatial[i]=x
        else:
            a,b=divmod(i,11)
            assert a<=b<=T
            if b==T:mult[a]=x
            else:spatial[i]=x
    if tag=='C':back={i|TB:x for i,x in mult.items()}
    elif tag=='S':back={320+i:x for i,x in mult.items()}
    else:back={11*i+T:x for i,x in mult.items()}
    assert spatial|back==dict(items)
    return spatial,mult


def wedge(p,form):
    out=defaultdict(Q)
    for i,a in enumerate(p):
        if not a:continue
        bit=1<<i
        for m,b in form.items():
            if m&bit:continue
            sg=(-1)**((m&(bit-1)).bit_count())
            out[m|bit]+=sg*a*b
    return {k:v for k,v in out.items() if v}


def geometry():
    h,_,_=hdata()
    shear=[Q(-5,22),Q(3,11),Q(-5,22),Q(3,11),0]
    p=[tuple(x)+tuple((0,)*5 if j<8 else [(-1)**(j-8)*s for s in shear])+(0,) for j,x in enumerate(h)]
    assert not any(map(sum,zip(*p)))
    inner=lambda q:2*sum(x*y for x,y in zip(q[:5],q[5:10]))+q[10]**2
    assert all(inner(x)==0 and x[10]==0 for x in p)
    masses=[inner(tuple(map(sum,zip(p[j],*(p[i] for i in s))))) for j in (8,9)
            for n in range(1,8) for s in combinations(range(8),n)]
    assert len(masses)==508 and all(masses)
    base=extend([],list(p))
    assert len(base)==5
    fs,weights=vp.load_public()
    count=0
    for j,weight in enumerate(weights):
        if not weight:continue
        for i in range(8):
            f=form(h[i],tuple(fs[j][2][i])+(0,))[1][1]
            original=list(f.items())
            spatial,b=split('C',original)
            assert spatial and not b and not any(k&TB for k in wedge(p[i],spatial))
            if len(base)<10:base=extend(base,covector_rows(original,'C'))
            count+=1
    assert count==1848 and len(base)==10 and kernel(base,11)==[[0]*10+[1]]
    return base,p,count


def linear_legendre(tag,curr,p):
    spatial,mult=split(tag,curr)
    if tag=='C':
        # The slice has p_t=0, so singling out dt in dC gives -d C_t.
        f=wedge(p,dict(curr))
        assert {k:v for k,v in f.items() if not k&TB}==wedge(p,spatial)
        # dt must cross three spatial indices when lowering to the F mask.
        assert {k^TB:v for k,v in f.items() if k&TB}==wedge(p,mult)
    elif tag=='H':
        metric=lambda i,j:int((j==(i+5)%10))
        K=[[ -Q(p[i]*mult.get(j,0)+p[j]*mult.get(i,0),2) for j in range(10)] for i in range(10)]
        tr=lambda v:sum(v[i][(i+5)%10] for i in range(10))
        pi=[[K[i][j]-metric(i,j)*tr(K) for j in range(10)] for i in range(10)]
        assert all(pi[i][j]-metric(i,j)*tr(pi)/9==K[i][j] for i in range(10) for j in range(10))


def run():
    base,p,neutral_count=geometry()
    types=Counter();terms=Counter();minimal=8
    c_rows=[];s_rows=[]
    raw=sha256()
    asset=WORK/'A0012-upper-payload-231.jsonl.gz'
    pinned=json.loads((WORK/'A0012-upper-payload-231.json').read_bytes())
    assert sha256(asset.read_bytes()).hexdigest()==pinned['compressed_sha256']
    linear=0
    checks=0
    with gzip.open(asset,'rb') as stream:
        for rec,line in enumerate(stream):
            raw.update(line)
            j,ori,axis,weight,bos,spin=json.loads(line)
            assert Q(weight)
            for leg,current in ((8+ori,bos),(9-ori,spin)):
                for m,(tag,scale,items) in current:
                    sp,t=split(tag,items)
                    name='both' if sp and t else 'multiplier' if t else 'spatial'
                    types[tag,m.bit_count(),name]+=1;checks+=1
                    if rec==0:
                        k=tuple(map(sum,zip(p[leg],*(p[i] for i in range(8) if m>>i&1))))
                        if tag in ('C','H'):linear_legendre(tag,items,k);linear+=1
                    if rec<8 and m==0:
                        (c_rows if tag=='C' else s_rows).extend(covector_rows(items,tag))
            for bm,_ in bos:
                for sm,_ in spin:
                    if bm&sm:continue
                    bare=8-(bm|sm).bit_count()
                    terms[bare]+=1
                    minimal=min(minimal,bare)
    assert rec+1==pinned['records']==1848 and raw.hexdigest()==pinned['raw_sha256']
    assert minimal==3 and types['C',0,'spatial']==1848 and types['S',0,'both']==462
    assert types['S',0,'spatial']==1386 and all(n<=4 for (t,n,k) in types if t in ('C','H'))
    base=extend(base,c_rows);rc=len(base);base=extend(base,s_rows);rs=len(base)
    assert (rc,rs)==(10,11)
    return dict(static_time_mode=T,neutral_wave_tests=neutral_count,upper_records=rec+1,
                current_tensor_reassemblies=checks,actual_single_charge_masses=508,
                single_fixture_form_and_metric_Legendre_tests=linear,
                normal_condition_ranks=[5,10,rc,rs],residual_common_axis_before_spin=[0]*10+[1],
                dressed_current_components={'/'.join(map(str,k)):v for k,v in sorted(types.items())},
                rigid_placements_by_required_bare_neutral_C=dict(sorted(terms.items())),
                minimum_rigid_bare_neutral_C=minimal,uncontracted_bare_time_gravitini=462,
                canonical_phase_support='All nine bare C waves spatial. The reference lapse and the time gravitino both enter the charge insertion.',
                raw_payload_sha256=raw.hexdigest())


if __name__=='__main__':
    print(json.dumps(run(),indent=2))
