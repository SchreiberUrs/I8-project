"""Nine-dimensional six-particle fourteen-derivative soft-null fibre and periodic-string parities."""
from pathlib import Path
import hashlib,sys,json
from itertools import combinations
from fractions import Fraction
W=Path(__file__).resolve().parent
S=W.parents[2]/'work/two-loop-strategy'
sys.path.insert(0,str(S))
from verify_six_wave_lift import constraints,exact_kernel,operator_on_vector,normal_rotation,combine,kinematics


def glterm(i,j,r,d):
    return [(d,((True,r+i),(False,r+j))),(-d,((True,r+4+j),(False,r+4+i)))]


def balanced(mask,k):
    if (mask&255).bit_count()!=k or (mask>>8).bit_count()!=k:
        return False
    weight=[sum(((mask>>(a+r))&1)-((mask>>(a+r+4))&1) for r in (0,8)) for a in range(4)]
    return weight[0]==weight[3] and weight[1]==weight[2]


def components(k):
    masks=[sum(1<<i for i in chosen) for chosen in combinations(range(16),2*k)]
    masks=[m for m in masks if balanced(m,k)]
    gens=[[(1,((True,i),(False,8+i))) for i in range(8)],
          sum((glterm(0,1,r,1)+glterm(2,3,r,-1) for r in (0,8)),[]),
          sum((glterm(1,2,r,1) for r in (0,8)),[])]
    sols=exact_kernel(constraints(gens,[{m:1} for m in masks]),len(masks))
    return [{masks[i]:v for i,v in sol.items()} for sol in sols]


def rank(vectors):
    masks=sorted(set().union(*(set(v) for v in vectors)))
    piv=[];prev=0;rows=[]
    for m in masks:
        v={i:d[m] for i,d in enumerate(vectors) if m in d}
        if not v:continue
        nk=len(exact_kernel(rows+[v],len(vectors)))
        if len(vectors)-nk>prev:
            piv.append(m);rows.append(v);prev+=1
            if prev==len(vectors):break
    return prev,piv


def classify():
    groups=[components(k) for k in (2,4,6)]
    pool=sum(groups,[])
    data={}
    for phase in (1,-1):
        candidates=[combine(v,pool) for v in exact_kernel(constraints([normal_rotation(phase)],pool),len(pool))]
        parity=lambda m:(m&0x0f0f).bit_count()%2
        def one(v,s):return {m:q for m,q in v.items() if parity(m)==s}
        even=[one(v,0) for v in candidates]
        odd=[one(v,1) for v in candidates]
        de,me=rank(even);do,mo=rank(odd)
        assert de+do==len(candidates)
        # Test whether the one-plane 10D initialization is the whole finite-rank soft-null freedom.
        te={i:v for i,v in enumerate(even) if v}
        ids=[m for m in sorted(set().union(*(set(x) for x in even))) if m!=0]
        data[phase]=dict(all=len(candidates),RR_even=de,RR_odd=do,even_masks=me,odd_masks=mo,
                         candidates=[{str(m):str(q) for m,q in v.items()} for v in candidates])
        print('phase',phase,'pre',list(map(len,groups)),'full/even/odd',len(candidates),de,do,'masks',me,mo,flush=True)
    return data


if __name__=='__main__':
    data=classify()
    f=W/'B9-compact-six.json';f.write_text(json.dumps(dict(by_sign=data,fixture_hafnian=kinematics()[1],
            inputs={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in
               (Path(__file__),S/'verify_six_wave_lift.py',S/'weight_twelve_flags.py')}),separators=(',',':'))+'\n',encoding='utf-8')
    print(hashlib.sha256(f.read_bytes()).hexdigest())

