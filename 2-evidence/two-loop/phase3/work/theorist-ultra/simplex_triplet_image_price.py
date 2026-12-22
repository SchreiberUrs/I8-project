"""Price the certified irreducible image of three physical hard states for every soft sextet."""
from ward_hard_triplet import *
from itertools import combinations_with_replacement
from collections import defaultdict,Counter
def run(save):
    fl=ROOT/'simplex-global-profile-price-02468.json';im=ROOT/'ward-triplet-image-65521.json'
    d=json.loads(fl.read_bytes());src=json.loads(im.read_bytes());rates={};names={}
    for w,k,q,prices,_,__ in d['rows']:
        fields=''.join(s*n for s,n in zip('HCS',map(int,k.split(','))))
        key=sum(CODES[s,z] for s,z in zip(fields,q));assert key not in rates
        rates[key]=prices;names[key]=[k,q]
    by=defaultdict(list)
    ir={m:[name for name,field,dim in terms] for m,terms in src['physical_fibre']}
    for profile,m,wins in src['rows']:
        key=sum(CODES[tuple(z)] for z in profile)
        for t in wins:by[m,t].append((key,profile))
    caps={};ns=Counter();selected=set()
    for soft in combinations_with_replacement(TYPES,6):
        h=tuple(sorted(4-q for s,q in soft));z=sum(q for s,q in soft);sc=sum(CODES[t] for t in soft)
        for w in (2,4,6,8,10):
            m=2*w+4+z
            if not 0<=m<=8:continue
            ns[w,h,m]+=1
            for j in range(5):
                pieces=[]
                for t in ir[m]:
                    a,pro=min(by[m,t],key=lambda u:rates[sc+u[0]][j])
                    pieces.append((rates[sc+a][j],t,a));selected.add((w,j+3,m,t,a))
                cost,t,a=max(pieces)
                key=w,j+3,h,m
                if key not in caps or caps[key][0]<cost:caps[key]=[cost,t,soft,names[sc+a]]
    for (w,h,m),n in ns.items():assert n==math.prod(1+h.count(d) for d in (2,4,6))
    pins={s.name:hashlib.sha256(s.read_bytes()).hexdigest() for s in (fl,im,Path(__file__),ROOT/'ward_hard_triplet.py')}
    out=dict(input_sha256=pins,soft_degree_profiles=sum(ns.values()),distinct_rank_weight_degree_irrep_and_hard_choices=len(selected),
             rows=[[w,r,list(h),m,*v] for (w,r,h,m),v in sorted(caps.items())])
    if save:(ROOT/'simplex-triplet-image-price.json').write_text(json.dumps(out,separators=(',',':'))+'\n',encoding='ascii')
    print('six-soft typed/charge cases',sum(ns.values()),'normal histogram rates',len(caps),'unique choices',len(selected))
if __name__=='__main__':run('--save' in sys.argv)

