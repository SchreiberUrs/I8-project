"""Close the four-origin WZ upper ledger under hard GL(m) characters and all first hardenings."""
from B7_hardening_cones import key
from B7_four_adjacent import R,Path,json,sha256,cache,Counter
from itertools import product
from collections import defaultdict
@cache
def parts(n,m,limit=99):
    if m==0:return [()] if n==0 else []
    return [(a,*b) for a in range(min(n,limit),-1,-1) for b in parts(n-a,m-1,a)]
@cache
def kostka(lam,wt):
    if sum(lam)!=sum(wt):return 0
    if len(lam)==1:return int(lam==wt)
    if not lam:return 1
    n=sum(wt[:-1]);v=0
    for sub in product(*(range(lam[i+1],lam[i]+1) for i in range(len(lam)-1))):
        if sum(sub)==n:v+=kostka(tuple(sub),wt[:-1])
    return v
def known(s):
    k=tuple(a for a,w in s);w=tuple(b for a,b in s)
    if not all(b==0 for a,b in s):
        key4=max(k)==4 and sum(w)==1 and (4,1) in s
        if key4:return 0
        if (3,1) in s and sum(w)==1:
            a=tuple(sorted(k,reverse=True))
            if a in ((3,1,1,1),(3,2,1,0),(3,3,0,0),(3,3,2,1)):return 0
            if a==(3,3,3,0):return 1
        if s==((0,0),(2,0),(2,0),(2,1)):return 0
        return None
    ans={(0,0,3,3):1,(0,1,2,3):1,(1,1,1,3):2,(0,2,2,2):0,(1,1,2,2):0,(0,3,3,3):1,(1,2,3,3):3,(2,2,2,3):3,(3,3,3,3):0}
    return ans.get(k,0) if max(k)<=3 else None
def run():
    src=R/'B7-hardening-cones.json';doc=json.loads(src.read_bytes());data=doc['rows']
    U={};old={};groups=defaultdict(dict);rec={}
    for r in data:
        s=key(r['k'],r['w']);rec[s]=r;old[s]=r['consistent_upper']
        v=known(s);U[s]=min(old[s],v) if v is not None else old[s]
        J=set(r['remaining']);S=tuple(k for i,(k,w) in enumerate(s) if i in J)
        f=tuple(sorted((k for i,(k,w) in enumerate(s) if i not in J),reverse=True))
        groups[S,len(f),sum(f)][f]=s
    iterations=[]
    while True:
        before=dict(U)
        for s,r in rec.items():
            for J,c,v,t in r['edges']:
                s2=tuple(sorted((k,w+int(i in J)) for i,(k,w) in enumerate(s)))
                U[s]=min(U[s],c+v+U.get(s2,0))
        for (S,m,n),idx in groups.items():
            if not m:continue
            ps=parts(n,m)
            bounds={a:U[idx[a]] if a in idx else 0 for a in ps}
            if S==(3,) and n in (0,3,6,9):
                fixed={3:(2,1,0),6:(2,2,2)}.get(n)
                bounds={a:min(q,kostka(fixed,a) if fixed else 0) for a,q in bounds.items()}
            cap={}
            for lam in ps:
                if not bounds[lam]:continue
                v=min(bounds[a]//t for a in ps if (t:=kostka(lam,a)))
                if v:cap[lam]=v
            for a,s in idx.items():U[s]=min(bounds[a],sum(v*kostka(lam,a) for lam,v in cap.items()))
        iterations.append(sum(U.values()))
        if before==U:break
    rows=[dict(k=[k for k,w in s],w=[w for k,w in s],before=old[s],after=v,remaining=rec[s]['remaining']) for s,v in U.items()]
    p=R/'B7-flavour-sieve.json';p.write_text(json.dumps(dict(rows=rows,iterations=iterations,inputs={q.name:sha256(q.read_bytes()).hexdigest() for q in (src,Path(__file__),R/'B6-one-origin-grades.json')}),separators=(',',':'))+'\n')
    print('counts old/new',sum(x>0 for x in old.values()),sum(x>0 for x in U.values()),'iterations',iterations,Counter(len(r['remaining']) for r in rows if r['after']),sha256(p.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':run()
