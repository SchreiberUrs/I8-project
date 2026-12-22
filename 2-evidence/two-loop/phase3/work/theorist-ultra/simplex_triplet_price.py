"""Minimax rates for each permitted physical hard-triplet replacement on the seven-site simplex."""
from ward_hard_triplet import *
from functools import lru_cache
from itertools import combinations_with_replacement

def run(save):
    fl=ROOT/'simplex-global-profile-price-02468.json';op=ROOT/'ward-hard-triplet-options.json'
    archive=json.loads(fl.read_bytes());options0=json.loads(op.read_bytes())
    rates={};names={}
    for w,k,q,p,_,__ in archive['rows']:
        typed=[(s,z) for s,z in zip(''.join(s*m for s,m in zip('HCS',map(int,k.split(',')))),q)]
        key=sum(CODES[t] for t in typed)
        assert key not in rates
        rates[key]=p;names[key]=[k,q]
    by=defaultdict(list);sig_by_m=defaultdict(set)
    for b,opts in options0['representatives_and_options']:
        entries=[(tuple(ss),a) for ss,a in opts]
        by[b.bit_count()].append((b,entries));sig_by_m[b.bit_count()].update(s for s,a in entries)
    caps={};ns=Counter();nchoices=0
    for soft in combinations_with_replacement(TYPES,6):
        typed=tuple(soft);softcode=sum(CODES[v] for v in typed)
        hist=tuple(sorted(4-q for s,q in typed));sums=sum(q for s,q in typed)
        for w in (2,4,6,8,10):
            m=2*w+4+sums
            if not 0<=m<=8:continue
            ns[w,hist,m]+=1
            costs={}
            for signature in sig_by_m[m]:
                raw=[rates[softcode+v] for v in signature]
                costs[signature]=tuple(map(max,zip(*raw)))
            for b,entries in by[m]:
                nchoices+=1
                for j in range(5):
                    value,chosen=min((costs[s][j],i) for i,(s,a) in enumerate(entries))
                    key=w,j+3,hist,m
                    if key in caps and caps[key][0]>=value:continue
                    sig,hard=entries[chosen];raw=max((softcode+x for x in sig),key=lambda x:rates[x][j])
                    caps[key]=[value,b,hard,typed,names[raw]]
    for (w,h,m),count in ns.items():assert count==math.prod(1+h.count(d) for d in (2,4,6))
    pins={s.name:hashlib.sha256(s.read_bytes()).hexdigest() for s in (fl,op,Path(__file__),ROOT/'ward_hard_triplet.py')}
    record=dict(input_sha256=pins,typed_soft_and_seventh_sector_count=sum(ns.values()),typed_soft_and_cube_representative_count=nchoices,
                rows=[[w,r,list(h),m,*v] for (w,r,h,m),v in sorted(caps.items())])
    if save:(ROOT/'simplex-triplet-price.json').write_text(json.dumps(record,separators=(',',':'))+'\n',encoding='ascii')
    print('sextet and seventh sectors',sum(ns.values()),'with flavour representatives',nchoices,'histograms',len(caps)//5)
if __name__=='__main__':run('--save' in sys.argv)

