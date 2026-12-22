"""Neighboring degrees and filtration-isolated entries of the four-origin supported page."""
from B7_four_intrinsic_census import *
@cache
def info(k,w):return single(k,3+w-k)
orbit={i:[(de,lam) for ii,de,lam in bott_table() if ii==i] for i in range(7)}
def layers(ks,ws,h):
    K=sum(ks);sumw=sum(ws);rows=Counter();tags=[]
    for word in product(*(info(k,w) for k,w in zip(ks,ws))):
        kinds,mt,ww,ns=zip(*word);i=20+2*sumw-2*K//3+(h-1)-sum(mt)
        if i not in orbit:continue
        x=kinds.count('X');y=kinds.count('Y')
        for de,lam in orbit[i]:
            b3=de+x+2*y-9-3*(h-1)
            if b3<0 or b3%3:continue
            b=b3//3;tw=h-1-i+2*b+2
            req=tuple(u-z-tw for u,z in zip(lam,(5,3,1)))
            if any(req[j]<req[j+1] for j in range(2)):continue
            key=tuple(sorted(ww));n=multiplicity(key,req)*prod(ns)
            if n:
                rows[i,b]+=n
                tags.append(dict(i=i,b=b,delta=de,kinds=''.join(kinds),mt=mt,levi=ww,target=req,n=n))
    return rows,tags
def run():
    src=R/'B7-four-intrinsic-census.json';v=json.loads(src.read_bytes());data=[];nz=[]
    for rec in v['rows']:
        k=rec['k'];w=rec['w'];vals=[layers(k,w,h) for h in range(3)]
        dims=[sum(r.values()) for r,t in vals];assert dims[1]==rec['upper']
        lb=max(0,dims[1]-dims[0]-dims[2])
        # A normal filtration first: subsequent maps cannot raise pole order b.
        # On a fixed b the relative-orbit spectral sequence is nondecreasing in i.
        # The unoriented conservative estimates below use only b on both sides.
        rows=[r for r,t in vals]
        for lo in range(4):
            for hi in range(lo,4):
                mid=sum(q for (i,b),q in rows[1].items() if lo<=b<=hi)
                fr=sum(q for (i,b),q in rows[0].items() if b>=lo)
                to=sum(q for (i,b),q in rows[2].items() if b<=hi)
                lb=max(lb,mid-fr-to)
        if lb:nz.append((k,w,dims,lb))
        data.append(dict(k=k,w=w,dimensions=dims,lower=lb,rows=[[[i,b,c] for (i,b),c in sorted(r.items())] for r in rows]))
    p=R/'B7-four-adjacent.json';p.write_text(json.dumps(dict(rows=data,inputs={q.name:sha256(q.read_bytes()).hexdigest() for q in (Path(__file__),src)}),separators=(',',':'))+'\n')
    print('conditional surviving windows',len(nz),nz[:45],sha256(p.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':run()
