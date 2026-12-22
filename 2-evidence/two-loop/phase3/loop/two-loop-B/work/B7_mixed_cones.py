"""Mixed hard Euler sheaves in the coefficient cone of every minimal hardening."""
from B7_mixed_hard_census import *
from B7_hardening_cones import key
from B7_flavour_sieve import known,parts
from collections import defaultdict
@cache
def read_word(soft,ws,hard,word,h):
    names,ts,ww,ns=zip(*word) if word else ((),(),(),())
    m=len(hard);N=sum(hard)
    uu=sum(3*t-4*w-2*(3+w-k) for k,w,t in zip(soft,ws,ts))
    de=6+3*h-names.count('X')-2*names.count('Y')
    v=0
    for i,dd,mu in bott_table():
        if dd!=de:continue
        g=h-i;pp=4+3*m+2*N-3*g-40+uu
        if pp%3:continue
        p=pp//3
        if not 0<=p<N or p>3*m:continue
        tw=g-m-p;req=tuple(x-y-tw for x,y in zip(mu,(5,3,1)))
        if sum(req)==2*N+sum(map(sum,ww)):
            v+=coupled(hard,p,tuple(sorted(ww)),req)*prod(ns)
    return v
@cache
def bound(soft,hard,mask):
    ws=tuple(max(0,k-3) for k in soft);prom=tuple(int(mask>>i&1) for i in range(len(soft)))
    new=tuple(w+a for w,a in zip(ws,prom))
    old=[info(k,w) for k,w in zip(soft,ws)];up=[info(k,w) for k,w in zip(soft,new)]
    img=[]
    for o,u,a in zip(old,up,prom):
        im=tuple((kind,t+2,x,n) for kind,t,x,n in o if kind not in ('X','Y')) if a else tuple(o)
        d={(kind,t,x):n for kind,t,x,n in u}
        assert all(n<=d.get((kind,t,x),0) for kind,t,x,n in im);img.append(im)
    cok=sum(read_word(soft,new,hard,v,0) for v in product(*up))-sum(read_word(soft,new,hard,v,0) for v in product(*img))
    ker=sum(read_word(soft,ws,hard,v,1) for v in product(*old) if any(a and z[0] in ('X','Y') for a,z in zip(prom,v)))
    assert cok>=0
    return cok+ker
def run():
    src=R/'B7-flavour-sieve.json';mixed=R/'B7-mixed-hard-census.json';oldcone=R/'B7-hardening-cones.json'
    orig=json.loads(src.read_bytes())['rows'];mix={key(r['k'],r['w']):r for r in json.loads(mixed.read_bytes())['rows']}
    old={key(r['k'],r['w']):r for r in json.loads(oldcone.read_bytes())['rows']}
    allU={key(r['k'],r['w']):r['after'] for r in orig};edges=defaultdict(list);groups=defaultdict(dict)
    for s,rec in old.items():
        ss=rec['remaining'];soft=tuple(s[j][0] for j in ss);hard=tuple(k for j,(k,w) in enumerate(s) if j not in ss)
        if s in mix:allU[s]=min(allU[s],mix[s]['dimensions'][1])
        groups[soft,len(hard),sum(hard)][hard[::-1]]=s
        for J,c,v,t in rec['edges']:
            dst=tuple(sorted((k,w+int(i in J)) for i,(k,w) in enumerate(s)))
            mask=sum(1<<j for j,i in enumerate(ss) if i in J)
            z=bound(soft,hard,mask) if sum(hard) else c+v
            edges[s].append((dst,min(c+v,z)))
    its=[]
    while True:
        last=dict(allU)
        for s in allU:
            for dst,z in edges[s]:allU[s]=min(allU[s],z+allU.get(dst,0))
        for (soft,m,n),idx in groups.items():
            if not m:continue
            ps=parts(n,m);b={a:allU[idx[a]] if a in idx else 0 for a in ps}
            cap={q:min(b[a]//t for a in ps if (t:=kostka(q,a))) for q in ps if b[q]}
            for a,s in idx.items():allU[s]=min(allU[s],sum(c*kostka(lam,a) for lam,c in cap.items()))
        its.append(sum(allU.values()))
        if last==allU:break
    rows=[dict(k=r['k'],w=r['w'],remaining=r['remaining'],before=r['after'],after=allU[key(r['k'],r['w'])]) for r in orig]
    p=R/'B7-mixed-cone-bounds.json';p.write_text(json.dumps(dict(rows=rows,iterations=its,inputs={q.name:sha256(q.read_bytes()).hexdigest() for q in (Path(__file__),src,mixed,oldcone)}),separators=(',',':'))+'\n')
    print('nonzero cases',sum(bool(r['after']) for r in rows),'range',Counter(len(r['remaining']) for r in rows if r['after']),'new eliminated',sum(bool(r['before']) and not r['after'] for r in rows),'reduced',sum(r['before']>r['after'] for r in rows),'sum',its,sha256(p.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':run()
