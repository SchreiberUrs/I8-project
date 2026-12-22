"""Exact normal bars of the first single hardening cone, with Spin7 orbital bounds."""
from B7_plane_normal_bars import *
from B7_four_intrinsic_census import single
@cache
def cok(k,w):
    # Every normalized pure old character injects into the new one after a plane momentum.
    a=3+w-k;new=Counter({(t,wt):n for kind,t,wt,n in single(k,a+1) if kind not in ('X','Y')})
    for kind,t,wt,n in single(k,a):
        if kind not in ('X','Y'):new[t+2,wt]-=n
    assert all(n>=0 for n in new.values())
    # β maps the remaining complete pairs; for k=2,3 one source lost its target to the
    # normalized generic old bottom, leaving a free source in this quotient.
    r=[]
    for (t,wt),count in sorted(new.items()):
        v=new[t,wt]
        if not v:continue
        nx=(t+1,tuple(x+1 for x in wt));y=min(v,new[nx])
        if y:r.append(('T',t,wt,y,1));new[nx]-=y
        if v>y:
            assert k in (2,3) and t==3,(k,t,wt)
            r.append(('B',t,wt,v-y,0))
        new[t,wt]=0
    return tuple(r)
def move(types,j,degree,mode):
    oldk,oldw=types[j];ns=list(types);ns[j]=(oldk,oldw+1);new=tuple(ns)
    def cases(t,which):
        # Covariant plane dressing after assigning one distinguished hardened slot is
        # only used in the fully labelled estimate; no longitudinal hard factor here.
        slots=[(k,w,1) for k,w in t];out=0
        choices=[bars(k,w) for k,w in t]
        choices[j]=cok(oldk,oldw) if which=='new' else tuple(v for v in bars(oldk,oldw) if v[0] in ('X','Y'))
        if not choices[j]:return 0
        h=degree if which=='new' else degree+1
        top=20+2*sum(w for k,w in t)-2*sum(k for k,w in t)//3+h-1
        for wd in product(*choices):
            bt=sum(a for _,a,_,_,_ in wd);xs=sum(v[0]=='X' for v in wd);ys=sum(v[0]=='Y' for v in wd)
            cs=tuple(sorted((v[2],1) for v in wd));cnt=prod(v[3] for v in wd);nb=sum(v[-1] for v in wd)
            for p,multp in enumerate(exterior_standard(tuple([1]*nb))):
                i=top-bt-p
                for ii,de,mu in bott_table():
                    if ii!=i:continue
                    e=de+xs+2*ys-9-3*(h-1)
                    if e<0 or e%3 or e and nb:continue
                    tw=h-i+1+2*(e//3)+p
                    req=tuple(a-z-tw for a,z in zip(mu,(5,3,1)))
                    out+=cnt*multp*highest(cs,(),0,req)
        return out
    return cases(new,'new'),cases(types,'old')
def main():
    src=R/'B7-bose-orbital-rows.json';normal=R/'B7-plane-normal-bars.json';a=json.loads(src.read_bytes())['rows'];nrm={key(z['k'],z['w']):z for z in json.loads(normal.read_bytes())['rows']}
    doc,uu,groups,edges=build();U={key(z['k'],z['w']):z['bose'] for z in a};rr=[]
    for s,v in list(U.items()):
        if not v:continue
        U[s]=min(v,nrm[s]['dimensions'][1]);ws=[]
        for j,(k,w) in enumerate(s):
            if k<2 or w!=max(0,k-3) or j and (k,w)==s[j-1]:continue
            dest=tuple(sorted(s[:j]+((k,w+1),)+s[j+1:]))
            x,y=move(s,j,0,'labelled')
            edges[s].append((dest,x+y));ws.append(dict(leg=j,extra=x,vertex=y,target=dest))
        rr.append(dict(s=s,edges=ws))
    its=[]
    while True:
        last=dict(U)
        for s in U:
            for t,v in edges[s]:U[s]=min(U[s],U.get(t,0)+v)
        for (sf,m,N),dd in groups.items():
            b={q:U.get(dd.get(q),0) for q in parts(N,m)}
            v={q:min(b[t]//c for t in b if (c:=kostka(q,t))) for q in b if b[q]}
            for q,s in dd.items():U[s]=min(U[s],sum(mul*kostka(t,q) for t,mul in v.items()))
        its.append(sum(U.values()))
        if last==U:break
    out=[dict(**r,normal=U[key(r['k'],r['w'])]) for r in a]
    print('cases',sum(bool(r['normal']) for r in out),'new eliminated',sum(r['bose']>0==r['normal'] for r in out),'smaller',sum(r['normal']<r['bose'] for r in out),'four',[(r['k'],r['normal']) for r in out if len(r['remaining'])==4 and r['bose']],flush=True)
    p=R/'B7-relative-normal-cones.json';p.write_text(json.dumps(dict(rows=out,edges=rr,iterations=its,inputs={q.name:sha256(q.read_bytes()).hexdigest() for q in (Path(__file__),src,normal)}),separators=(',',':'))+'\n');print(sha256(p.read_bytes()).hexdigest())
if __name__=='__main__':main()
