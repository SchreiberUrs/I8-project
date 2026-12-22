"""One rational signed-orthogonal reflection for all five nine-leg partitions and 35 five-ray centers."""
from five_ray_ward_sites import *
from itertools import permutations
from functools import lru_cache
from time import monotonic
SIGN=(1,1,1,-1,-1,-1,-1,-1,-1)
def lift(a,parts):
    # Relabel the merged directions and, if needed, reverse all momenta so exactly three child slots are positive.
    for flip in (1,-1):
        sg=tuple(flip*x for x in (1,1,1,-1,-1))
        for order in permutations(parts):
            if sum(v for v,s in zip(order,sg) if s==1)!=3:continue
            rows=[]
            for i,(v,s) in enumerate(zip(order,sg)):
                for c in unit(v,i):rows.append([s,c*a[0][i],c*a[1][i]])
            rows.sort(key=lambda x:-x[0])
            assert tuple(x[0] for x in rows)==SIGN
            return [[r[1] for r in rows],[r[2] for r in rows]],order,flip
    raise AssertionError(parts)
def reflect(a,u):
    d=sum(s*x*x for s,x in zip(SIGN,u));assert d
    return [[x-2*F(sum(s*y*t for s,y,t in zip(SIGN,row,u)),d)*v for x,v in zip(row,u)] for row in a]
def masses(p):
    N=1<<len(SIGN);a,b=p;v=[(s*mod(x)**2%P,s*mod(x)*mod(y)%P,s*mod(y)**2%P) for s,x,y in zip(SIGN,a,b)]
    sums=[(0,0,0)]
    for tup in v:
        sums.extend([tuple((x+y)%P for x,y in zip(old,tup)) for old in sums])
    assert len(sums)==N and sums[-1]==(0,0,0)
    out=[]
    for m,(x,y,z) in enumerate(sums[:N//2]):
        if 2<=m.bit_count()<=len(v)-2:out.append((x*z-y*y)%P)
    assert len(out)==246
    return out
def run(save):
    inp=ROOT/'five-ray-ward-sites.json';doc=json.loads(inp.read_bytes());parts=[x['cluster_sizes'] for x in doc['nine_leg_partitions']]
    base=[]
    for it in doc['sites']:
        a,ops=sample(it['seed'],5,(1,1,1,-1,-1));assert ops==it['rotations']
        for spl in parts:
            q,order,sg=lift(a,spl);base.append((it['seed'],spl,order,sg,q))
    rng=random.Random(90710);full=0
    # A zero modulo P can still be a perfectly regular rational mass. Check it in Q.
    for trial in range(12):
        u=[rng.randrange(1,21) for i in SIGN];d=sum(s*x*x for s,x in zip(SIGN,u))
        if not d or d%P==0:continue
        receipts=[];bad=False;true_checks=0
        for seed,spl,order,sg,q in base:
            r=reflect(q,u);ms=masses(r)
            if 0 in ms:
                sel=[m for m in range(256) if 2<=m.bit_count()<=7]
                for h,v in enumerate(ms):
                    if v:continue
                    m=sel[h];idx=[i for i in range(9) if m>>i&1];x=sum(SIGN[i]*r[0][i]**2 for i in idx);y=sum(SIGN[i]*r[0][i]*r[1][i] for i in idx);z=sum(SIGN[i]*r[1][i]**2 for i in idx)
                    true_checks+=1
                    if x*z==y*y:bad=True;break
            if bad:break
            digest=sha256(b''.join(v.to_bytes(2,'little') for v in ms)).hexdigest()
            receipts.append([seed,spl,order,sg,digest,ms.count(0)])
        if not bad:
            assert len(receipts)==175;full=1;break
    assert full
    files=(Path(__file__),inp,ROOT/'five_ray_ward_sites.py')
    z=dict(input_sha256={s.name:sha256(s.read_bytes()).hexdigest() for s in files},reflection_vector=u,metric=SIGN,reflection_norm=d,
           trials=trial+1,sites=len(receipts),proper_channels_checked=246*len(receipts),exact_rational_fallbacks=true_checks,prime=P,receipts=receipts)
    if save:(ROOT/'five-ray-regular-translate.json').write_text(json.dumps(z,indent=2)+'\n',encoding='ascii')
    print(u,d,len(receipts),246*len(receipts),true_checks)
if __name__=='__main__':run('--save' in sys.argv)
