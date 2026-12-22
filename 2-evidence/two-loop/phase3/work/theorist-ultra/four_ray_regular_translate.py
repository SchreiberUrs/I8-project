"""Fifty real four-ray centers on both isotropic rulings, split using a common (3,6) label signature."""
from five_ray_regular_translate import *
def allocate(parts,group_sign):
    # First position in every ray carries its effective sign. Independently distribute the surplus signs.
    signs=[[s]+[-1]*(v-1) for v,s in zip(parts,group_sign)]
    extra=3-sum(s==1 for s in group_sign)
    for v in signs:
        for i in range(1,len(v)):
            if extra:v[i]=1;extra-=1
    assert not extra and sum(s==1 for v in signs for s in v)==3
    return signs

def rays(t,sg):
    s=2*t/(1+t*t);c=(1-t*t)/(1+t*t)
    return [[F(1),F(0),c,-sg*s],[F(0),F(1),s,sg*c]],s,c
def mix(a,parts):
    gs=(1,1,-1,-1);groups=allocate(parts,gs);rows=[]
    for ix,(g,sp,v) in enumerate(zip(gs,groups,parts)):
        t=[F(i+1,2*v*v+ix) for i in range(v-1)]
        z=sum((F(g*s)*h*h for s,h in zip(sp[1:],t)),F(0))
        c=[(1-z)/(1+z),*(2*h/(1+z) for h in t)]
        assert all(c) and sum(s*h*h for s,h in zip(sp,c))==g
        for s,w in zip(sp,c):rows.append((s,a[0][ix]*w,a[1][ix]*w))
    rows.sort(key=lambda r:-r[0]);assert tuple(v[0] for v in rows)==SIGN
    return [[r[1] for r in rows],[r[2] for r in rows]]
def run(save):
    src=ROOT/'five-ray-regular-translate.json';u=json.loads(src.read_bytes())['reflection_vector']
    sets=[tuple(reversed(v)) for v in combinations_with_replacement(range(1,7),4) if sum(v)==9]
    receipts=[];fallback=0;piv=[]
    for sg in (-1,1):
        basis={}
        for h in range(2,27):
            a,s,c=rays(F(h),sg);v=[mod(c**j) for j in range(13)]+[mod(s*c**j) for j in range(12)]
            assert all(brackets(a)) and pivot(basis,v)
            for g in sets:
                rr=reflect(mix(a,g),u);ms=masses(rr);checked=0
                if 0 in ms:
                    masks=[m for m in range(256) if 2<=m.bit_count()<=7]
                    for idx,k in enumerate(ms):
                        if k:continue
                        ids=[i for i in range(9) if masks[idx]>>i&1]
                        aa,bb,cc=[sum(SIGN[i]*(rr[0][i]**(2-j))*(rr[1][i]**j) for i in ids) for j in range(3)]
                        assert aa*cc!=bb*bb,(h,sg,g,ids)
                        checked+=1
                fallback+=checked
                receipts.append([sg,h,g,checked,sha256(b''.join(v.to_bytes(2,'little') for v in ms)).hexdigest()])
        piv.append(sorted(basis))
    pins={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),ROOT/'five_ray_regular_translate.py',ROOT/'five_ray_ward_sites.py',src)}
    z=dict(input_sha256=pins,reflection=u,centers_on_each_component=25,partitions=sets,rank_pivots=piv,proper_channels=len(receipts)*246,
           rational_fallbacks=fallback,translated_sites=len(receipts),receipts=receipts)
    if save:(ROOT/'four-ray-regular-translate.json').write_text(json.dumps(z,indent=2)+'\n',encoding='ascii')
    print(len(sets),len(receipts),len(receipts)*246,fallback)
if __name__=='__main__':run('--save' in sys.argv)
