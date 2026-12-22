"""Resolve actual B21 stationary currents by their marked roots and test the Grassmann signs on signed projections."""
from collections import Counter
from itertools import product,combinations,combinations_with_replacement
from fractions import Fraction as Q
from functools import cache
from time import process_time
import gzip,json,struct
from price_root_profiles import COST,read,check_stop,partitions
from bench_b21_join import WORK,single_core

def actual():
    site=read(WORK/'B21-site.json');spin=read(WORK/'B21-fermion-trees.json')['cases']
    hs=list(combinations_with_replacement(range(11),2));bits=[sum(1<<i for i in x) for x in combinations(range(11),3)]
    data={}
    for row in site['currents']:
        m=row['mask']
        for j,raw in enumerate((row['metric'],row['three_form'])):
            if not raw:continue
            if j==0:vv={i:Q(x) for i,x in raw if i//11<=i%11}
            else:vv={int(i):Q(x) for i,x in raw.items()}
            if vv:data[m,j]=vv
    for leg,s in enumerate(spin):
        for k,v in s['currents'].items():
            if v:data[(128<<leg)|int(k),2]={i:Q(x) for i,x in v}
    b=memoryview(gzip.decompress((WORK/'B21-both-spin-trees.bin.gz').read_bytes()));at=0
    def i32():
        nonlocal at
        v=struct.unpack_from('<i',b,at)[0];at+=4;return v
    def bigint():
        nonlocal at
        n=i32();x=int.from_bytes(b[at:at+n],'little',signed=True);at+=n;return x
    for k in range(256):
        den=bigint();m=k//2;vx=[{},{}]
        for j in range(i32()):
            idx=i32();v=bigint()
            if k%2==0 and m.bit_count()<=5 and v:
                if idx<66:a,c=hs[idx];vx[0][11*a+c]=Q(v,den)
                else:vx[1][bits[idx-66]]=Q(v,den)
        if k%2==0 and m.bit_count()<=5:
            for j,v in enumerate(vx):
                if v:data[384|m,j]=v
    assert at==len(b)
    return site,data
def main():
    check_stop();single_core();st=process_time();site,d=actual();src=read(WORK/'B21-site-separate-price.json')
    ref={tuple(map(tuple,r['root_signature'])):r['multiplicity'] for r in src['catalogue']}
    opts={m:[f for f in range(3) if (m,f) in d] for m in range(1,512)}
    q0=site['twice_charges'];qs={m:tuple(sum(q0[i][j] for i in range(9) if m>>i&1) for j in (0,1)) for m in opts}
    def tag(m,f):return (f,*qs[m],int(m.bit_count()>1))
    fixed={}
    for m,f in d:
        assert (f==2)==(int(bool(m&128))+int(bool(m&256))==1)
    @cache
    def assignments(rem):
        z=[]
        for blocks in partitions(rem):
            for fs in product(*(opts[b] for b in blocks)):z.append(tuple(zip(blocks,fs)))
        return z
    golden=Counter(tuple(sorted(tag(m,f) for m,f in p)) for p in assignments(511))
    assert golden==ref and sum(ref.values())==12828 and len(ref)==1423
    checks=[];marks=(1,64,128,256,129,384,3,193)
    for p in (65521,100003):
        def red(x):return x.numerator%p*pow(x.denominator%p,-1,p)%p
        def weights(i,j,f):return pow(71+13*f+19*j,(3*i+7)%(p-1),p)
        scal={(m,f):tuple(sum(red(x)*weights(i,j,f) for i,x in v.items())%p for j in range(2 if f==2 else 1)) for (m,f),v in d.items()}
        def testvalue(t):
            val=1;odd=[];order=[]
            for m,f in t:
                if f==2:odd.append(scal[m,f])
                else:val=val*scal[m,f][0]%p
                if m&128:order.append(0)
                if m&256:order.append(1)
            if odd:assert len(odd)==2;val=val*(odd[0][0]*odd[1][1]-odd[1][0]*odd[0][1])%p
            return val if order==[0,1] else -val
        full=sum(testvalue(t) for t in assignments(511))%p;assert full
        for mark in marks:
            hist=Counter();tot=0;changes=0;cases=0;nonzero=0
            def partial(rem,need,fixed):
                nonlocal tot,changes,cases,nonzero
                if need:
                    b=need&-need;a=rem^b;s=a
                    while True:
                        mask=b|s
                        for f in opts[mask]:partial(rem^mask,need&~mask,fixed+((mask,f),))
                        if not s:break
                        s=(s-1)&a
                    return
                for tail in assignments(rem):
                    t=fixed+tail
                    if len(t)<2:continue
                    h=tuple(sorted(tag(m,f) for m,f in t));hist[h]+=1;v=testvalue(t);tot+=v;nonzero+=bool(v);cases+=1
                    odd=[m for m,f in t if f==2]
                    if len(odd)==2 and (odd[0]&-odd[0])>(odd[1]&-odd[1]):changes+=1
            partial(511,mark,());assert hist==ref and tot%p==full
            checks.append(dict(prime=p,mark=mark,placements=cases,reordered_odd_pairs=changes,nonzero_terms=nonzero,signed_projection=full))
    assert any(x['reordered_odd_pairs'] for x in checks)
    out=dict(actual_nonzero_current_species=len(d),proper_subsets_with_currents=len({m for m,f in d}),
          actual_catalogue_signatures=len(ref),checks=checks,cpu_s=process_time()-st)
    check_stop();(COST/'marked-physical-control.json').write_text(json.dumps(out)+'\n','ascii')
    print('actual B21 placements',12828,'signatures',len(ref),'signed comparisons',len(checks),'nonzero residues',sorted(set(x['signed_projection'] for x in checks)),'CPU',out['cpu_s'],flush=True)
if __name__=='__main__':main()
