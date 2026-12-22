"""Hard Bose section ceiling at every surviving partially stabilized four-origin pattern."""
from B7_mixed_cones import *
from B5_soft_hard_section_replay import mult
from math import comb
@cache
def hard_shapes(soft,N,lam):
    m=4-len(soft);n=3+m;S=sum(soft);sw=sum(max(0,k-3) for k in soft);r=soft.count(2)
    assert len(lam)==m and sum(lam)==N and (S+N)%3==0
    L=3*m-1+(2*S-N)//3-sw
    labels=[]
    for j in range(1+r//2):
        q=(L+r-j,L+j)+lam
        if min(q)<0 or any(a<b for a,b in zip(q,q[1:])):continue
        q=tuple(v for v in q if v);sm=mult(n,q)
        if sm and (n==3 or sum(q)>=3*(n-1)):labels.append((q,sm,comb(r,j)-(comb(r,j-1) if j else 0)))
    return tuple(labels)
def build():
    src=R/'B7-mixed-cone-bounds.json';old=R/'B7-hardening-cones.json';doc=json.loads(src.read_bytes())['rows']
    oldr={key(r['k'],r['w']):r for r in json.loads(old.read_bytes())['rows']};U={};groups=defaultdict(dict);edges=defaultdict(list);meta={}
    for r in doc:
        s=key(r['k'],r['w']);U[s]=r['after'];rem=tuple(r['remaining']);soft=tuple(s[i][0] for i in rem);hard=tuple(sorted([k for i,(k,w) in enumerate(s) if i not in rem],reverse=True))
        groups[soft,len(hard),sum(hard)][hard]=s
        for J,c,v,d in oldr[s]['edges']:
            t=tuple(sorted((k,w+int(i in J)) for i,(k,w) in enumerate(s)));mask=sum(1<<j for j,i in enumerate(rem) if i in J)
            upper=min(c+v,bound(soft,tuple(sorted(hard)),mask)) if sum(hard) else c+v
            edges[s].append((t,upper))
    return doc,U,groups,edges
def iterate(doc,U,groups,edges,refined={},prove_known=True):
    iterations=[];enc={};allshapes=Counter()
    while True:
        prev=dict(U)
        for s in U:
            for dst,ker in edges[s]:U[s]=min(U[s],U.get(dst,0)+ker)
        for (sf,m,n),dd in groups.items():
            if not m:continue
            ps=parts(n,m);b={a:U.get(dd.get(a),0) for a in ps}
            cap={q:min(b[a]//c for a in ps if (c:=kostka(q,a))) for q in ps if b[q]}
            for q in list(cap):
                if not cap[q]:continue
                ls=list(hard_shapes(sf,n,q))
                if prove_known and ((sf==(3,) and n in (6,9,12,15)) or (sf==(3,3) and n==0)):ls=[]
                before=cap[q];ls=[(shape,mult,spin) for shape,mult,spin in ls if refined.get((3+m,shape),mult)>0]
                if not ls:cap[q]=0
                enc[(sf,n,q)]=dict(soft=sf,N=n,nu=q,transverse_cap=before,shapes=ls)
            for a,s in dd.items():U[s]=min(U[s],sum(v*kostka(q,a) for q,v in cap.items()))
        iterations.append(sum(U.values()))
        if U==prev:break
    rows=[dict(**r,regular=U[key(r['k'],r['w'])]) for r in doc]
    for e in enc.values():
        for shape,mt,_ in e['shapes']:allshapes[3+len(e['nu']),shape]=mt
    return rows,iterations,list(enc.values()),[(n,q,m) for (n,q),m in sorted(allshapes.items())]
def main():
    doc,U,groups,edges=build();rows,iterations,labels,shapes=iterate(doc,U,groups,edges)
    print('nonzero',sum(bool(r['regular']) for r in rows),Counter(len(r['remaining']) for r in rows if r['regular']), 'shape counts',Counter(n for n,q,m in shapes),'sizes',Counter((n,0 if m<=2 else 1 if m<=15 else 2 if m<=100 else 3 if m<=500 else 4) for n,q,m in shapes),flush=True)
    p=R/'B7-hard-longitudes.json';p.write_text(json.dumps(dict(rows=rows,iterations=iterations,labels=labels,shapes=shapes,inputs={k.name:sha256(k.read_bytes()).hexdigest() for k in (Path(__file__),R/'B7-mixed-cone-bounds.json',R/'B7-anchor-soft-lattice.json')}),separators=(',',':'))+'\n')
    print(sha256(p.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':main()
