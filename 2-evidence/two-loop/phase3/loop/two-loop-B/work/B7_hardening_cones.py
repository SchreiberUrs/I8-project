"""Control every first-hardening kernel by its actual pure one-leg coefficient cone."""
from B7_four_adjacent import *
from itertools import combinations
def mult1(word,ks,ws,h):
    kinds,mt,ww,ns=zip(*word);K=sum(ks);i=20+2*sum(ws)-2*K//3+(h-1)-sum(mt)
    if i not in orbit:return 0
    x=kinds.count('X');y=kinds.count('Y');z=0
    for de,lam in orbit[i]:
        b3=de+x+2*y-9-3*(h-1)
        if b3<0 or b3%3:continue
        b=b3//3;tw=h-1-i+2*b+2
        req=tuple(u-z-tw for u,z in zip(lam,(5,3,1)))
        z+=multiplicity(tuple(sorted(ww)),req)*prod(ns)
    return z
@cache
def cap(ks,ws,J):
    ws2=tuple(w+int(i in J) for i,w in enumerate(ws))
    old=[info(k,w) for k,w in zip(ks,ws)];new=[info(k,w) for k,w in zip(ks,ws2)]
    # The vertex summands are killed by tangential momentum. On each normalized
    # polynomial factor the injection preserves its GL3 highest weight.
    surviving=[]
    for i,(a,b) in enumerate(zip(old,new)):
        if i not in J:surviving.append(b);continue
        img=Counter({(n,t+2,u):c for n,t,u,c in a if n not in ('X','Y')})
        counts=Counter({(n,t,u):c for n,t,u,c in b})
        assert all(v<=counts[k] for k,v in img.items()),(ks,ws,J,img,counts)
        surviving.append([(*k,v) for k,v in img.items() if v])
    full=sum(mult1(z,ks,ws2,0) for z in product(*new))
    img=sum(mult1(z,ks,ws2,0) for z in product(*surviving))
    ker=sum(mult1(z,ks,ws,1) for z in product(*old) if any(z[j][0] in ('X','Y') for j in J))
    assert full>=img
    return full-img,ker
def key(ks,ws):return tuple(sorted(zip(ks,ws)))
def run():
    src=R/'B7-four-intrinsic-census.json';c=json.loads(src.read_bytes())['rows']
    upper={key(r['k'],r['w']):r['upper'] for r in c}
    def remaining(s):return tuple(i for i,(k,w) in enumerate(s) if k>=2 and w==max(0,k-3))
    result={};details=[]
    for s in sorted(upper,key=lambda v:(len(remaining(v)),v)):
        k,w=map(tuple,zip(*s));J=remaining(s);v=upper[s];edges=[];seen=set()
        if not J:v=0 # WZ eliminates the entire all-hard endpoint.
        for n in range(1,len(J)+1):
            for js in combinations(J,n):
                w2=tuple(h+int(i in js) for i,h in enumerate(w));dst=key(k,w2)
                if dst in seen:continue
                seen.add(dst)
                img,ker=cap(k,w,js);target=result.get(dst,0)
                v=min(v,img+ker+target)
                edges.append([list(js),img,ker,target])
        result[s]=v
        details.append(dict(k=k,w=w,pure_upper=upper[s],consistent_upper=v,remaining=J,edges=edges))
    p=R/'B7-hardening-cones.json';p.write_text(json.dumps(dict(rows=details,inputs={q.name:sha256(q.read_bytes()).hexdigest() for q in (Path(__file__),src,R/'B7_four_adjacent.py')}),separators=(',',':'))+'\n')
    print('chart bounds',Counter(len(remaining(s)) for s,v in result.items() if v),'eliminated',sum(v==0 for v in result.values()),'reduced',sum(v<upper[s] for s,v in result.items()),'max k',max(max(k for k,w in s) for s,v in result.items() if v),sha256(p.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':run()
