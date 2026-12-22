"""Rank witness from four hard legs and five soft limits; physical pairs chosen per soft profile."""
import json, sys, time
from collections import Counter
from itertools import combinations_with_replacement
from price_root_profiles import COST,ULTRA,read,check_stop

def load_values():
    data=read(ULTRA/"simplex-global-profile-price-02468.json")["rows"]
    rows={}
    for i,(w,k,q,v,b,c) in enumerate(data):
        word="".join(s*n for s,n in zip("HCS",map(int,k.split(","))))
        pat=tuple(sorted(zip(word,q)))
        rows[pat]=(i,v)
    return rows

def main():
    from refine_portfolio import BothMenus
    st=time.perf_counter()
    m=BothMenus()
    vals,known=m.history();vals=m.conservative(vals,known)
    key={tuple(sorted(zip(s,q))):i for i,(s,q) in enumerate(zip(m.word,m.q))}
    pairs=[((s,-x),(s,x)) for s,x in (("H",4),("H",2),("H",0),("C",2),("C",0),("S",3),("S",1))]
    four=sorted(set(tuple(sorted(a+b)) for a,b in combinations_with_replacement(pairs,2)))
    # Optional extension uses actually nonzero homogeneous four-leg Ward projections.
    if len(sys.argv)>1:
        extra=read(COST/sys.argv[1])
        four=sorted(set(four)|{tuple(map(tuple,r["profile"])) for r in extra["valid"]})
    cells=[(w,r) for w in (2,4,6,8,10) for r in (3,4,5,6,7)]
    maxima={k:(0.,None,None) for k in cells};samples=Counter()
    for soft in combinations_with_replacement(m.types,5):
        s=-sum(q for f,q in soft)
        if s%2 or not 2<=s//2<=10 or (s//2)%2:continue
        w=s//2
        candidates=[key[tuple(sorted(p+soft))] for p in four]
        samples[w]+=1
        for r in range(3,8):
            v,i=min((vals[i][r-3],i) for i in candidates)
            if v>maxima[w,r][0]:maxima[w,r]=(v,list(soft),i)
    rows=[]
    for w,r in cells:
        cap,soft,i=maxima[w,r]
        orig=m.family[w,r][0]
        rows.append(dict(weight=w,rank=r,soft=soft,limiting_profile=i,original=orig,hard_four=cap,ratio=orig/cap if cap else None))
        if r<=6: print(w,r,int(orig),int(cap),soft,i,flush=True)
    out=dict(physical_hard_profiles=len(four),cases_by_weight=samples,rows=rows,elapsed_s=time.perf_counter()-st)
    dst="four-hard-pairs.json" if len(sys.argv)==1 else "four-hard-all.json"
    (COST/dst).write_text(json.dumps(out,indent=2)+"\n",encoding="ascii")
if __name__=="__main__":main()
