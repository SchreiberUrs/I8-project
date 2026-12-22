"""Classify the physical three-hard-slot replacements of every simplex occupation coefficient."""
from ward_simplex_representations import *
from itertools import product,permutations,combinations_with_replacement
from collections import Counter,defaultdict
from functools import lru_cache
import hashlib

# Twelve physical species/normal charge classes, encoded as additive multiset digits.
TYPES=tuple([('H',q) for q in (-4,-2,0,2,4)]+[('C',q) for q in (-2,0,2)]+[('S',q) for q in (-3,-1,1,3)])
CODES={s:1<<(4*j) for j,s in enumerate(TYPES)}
WEIGHTS=tuple(product((1,-1),repeat=3))
def add_weights(ww):
    return tuple(map(sum,zip(*ww)))
V=tuple((q,0,0,0) for q in (2,-2))+tuple((0,*(a*int(i==j) for i in range(3))) for j in range(3) for a in (2,-2))+((0,0,0,0),)
SUPPORT={'H':{add_weights(x) for x in combinations_with_replacement(V,2)},'C':{add_weights(x) for x in combinations(V,3)}}
def physical(mask):
    n=mask.bit_count();q=4-n
    if n%2:return (CODES['S',q],)
    t=tuple(sum(v[i] for j,v in enumerate(WEIGHTS) if mask>>j&1) for i in range(3))
    result=tuple(CODES[c,q] for c in ('H','C') if (q,*t) in SUPPORT[c])
    assert result
    return result

def cube_orbits():
    perms=[[WEIGHTS.index(tuple(w[order[i]]*sg[i] for i in range(3))) for w in WEIGHTS] for order in permutations(range(3)) for sg in WEIGHTS]
    classes={}
    for mask in range(256):
        orbit={sum(1<<p[i] for i in range(8) if mask>>i&1) for p in perms}
        classes[mask]=min(orbit)
    return classes
@lru_cache(None)
def options(mask):
    spec=[physical(i) for i in range(256)]
    opts={}
    for choice in product(range(3),repeat=8):
        a=[0,0,0]
        for i,c in enumerate(choice):
            if mask>>i&1:
                for k in range(3):
                    if k!=c:a[k]|=1<<i
            else:a[c]|=1<<i
        assert a[0]|a[1]|a[2]==255 and not a[0]&a[1]&a[2]
        signature=tuple(sorted(set(x+y+z for x,y,z in product(*(spec[m] for m in a)))))
        if signature not in opts:opts[signature]=tuple(a)
    # An option with a strict subset of the same compatible physical profiles dominates.
    by_size=sorted(opts,key=len);keep={}
    for s in by_size:
        st=set(s)
        if not any(len(t)<len(s) and set(t)<=st for t in keep):keep[s]=opts[s]
    return keep

def run(save):
    classes=cube_orbits();records=[];counts=[]
    for m in sorted(set(classes.values())):
        opt=options(m)
        counts.append((m,m.bit_count(),len(opt)))
        records.append([m,[[list(k),list(v)] for k,v in opt.items()]])
    piv=[[1,0,1],[0,1,-6]]
    single=[piv[0][i]-piv[1][i] for i in range(3)]
    double=[piv[0][i]*piv[1][j]-piv[0][j]*piv[1][i] for i,j in combinations(range(3),2)]
    assert single==[1,-1,7] and double==[1,-6,-1]
    rec=dict(input_sha256={Path(__file__).name:hashlib.sha256(Path(__file__).read_bytes()).hexdigest()},singleton_pivots=single,double_pivots=double,one_site_codes=[[s,q,v] for (s,q),v in CODES.items()],cube_representative=[classes[m] for m in range(256)],representatives_and_options=records)
    if save:(ROOT/'ward-hard-triplet-options.json').write_text(json.dumps(rec,separators=(',',':'))+'\n',encoding='ascii')
    print('physical masks',Counter(tuple(k for (k,q),v in CODES.items() if v in physical(m)) for m in range(256)))
    print('cube orbits',len(counts),'options',sum(v for m,d,v in counts),counts)
if __name__=='__main__':run('--save' in sys.argv)

