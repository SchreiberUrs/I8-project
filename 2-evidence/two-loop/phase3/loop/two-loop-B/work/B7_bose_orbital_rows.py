"""Pure orbital rows simultaneous in the true hard Schur type and all equal soft-label permutations."""
from B7_cubic_section_character import *
from B7_mixed_hard_census import euler,char,conv,PER as PER3
from math import factorial
@cache
def hook(nu,p):
    m=len(nu);out=Counter()
    for pi in permutations(range(m)):
        sg=(-1)**sum(x>y for i,x in enumerate(pi) for y in pi[i+1:])
        a=tuple(nu[i]-i+pi[i] for i in range(m))
        if min(a)<0:continue
        for w,t in euler(tuple(sorted(a)),p).items():out[w]+=sg*t
    assert min(out.values(),default=0)>=0
    return {w:t for w,t in out.items() if t}
@cache
def factors(cs):
    if not cs:return {(0,0,0):1}
    w,j=cs[-1];a={tuple(j*k for k in q):c for q,c in char(w).items()}
    return conv(factors(cs[:-1]),a)
@cache
def highest(cs,nu,p,req):
    A=factors(cs);B=hook(nu,p) if nu else {(0,0,0):1}
    if len(A)>len(B):A,B=B,A
    v=0
    for pi,sg in PER3:
        z=tuple(req[i]+2*(pi[i]-i) for i in range(3))
        for q,c in A.items():v+=sg*c*B.get(tuple(x-y for x,y in zip(z,q)),0)
    return v
@cache
def cys(n,d=99):
    if not n:return [()]
    return [(k,*t) for k in range(min(n,d),0,-1) for t in cys(n-k,k)]
def reps(r,c,j):
    b=Counter({0:1})
    for a in c:b.update({k+a:v for k,v in b.copy().items()})
    return b[j]-(b[j-1] if j else 0)
def nzcyc(c):return prod(j**m*factorial(m) for j,m in Counter(c).items())
@cache
def rows(soft,nu,h):
    m=4-len(soft);N=sum(nu)
    if m and not N:raise ValueError('separate homogeneous 3330 control')
    by=Counter(soft);r=by[2];out=Counter();fac=prod(factorial(t) for t in by.values())
    for cls in product(*(cys(v) for k,v in by.items())):
        tau=next((c for k,c in zip(by,cls) if k==2),());size=fac//prod(nzcyc(c) for c in cls)
        slots=tuple((k,l) for k,c in zip(by,cls) for l in c);opts=[info(k,max(0,k-3)) for k,l in slots]
        for word in product(*opts):
            x=sum(l for (k,l),(t,o,ww,u) in zip(slots,word) if t=='X');y=sum(l for (k,l),(t,o,ww,u) in zip(slots,word) if t=='Y')
            mt=sum(l*o for (k,l),(t,o,ww,u) in zip(slots,word));sg=(-1)**sum((l-1)*(o%2) for (k,l),(t,o,ww,u) in zip(slots,word))
            cs=tuple(sorted((ww,l) for (k,l),(t,o,ww,u) in zip(slots,word)));cnt=prod(u for t,o,ww,u in word)
            w=sum(max(0,k-3) for k in soft);sumalpha=3*len(soft)+w-sum(soft)
            for i,de,mu in bott_table():
                g=h-i
                if m:
                    if de!=6+3*h-x-2*y:continue
                    num=4+3*m+2*N-3*g-40+3*mt-4*w-2*sumalpha
                    if num%3:continue
                    p=num//3
                    if not 0<=p<N or p>3*m:continue
                    tw=g-m-p
                else:
                    if mt!=20+2*w-2*sum(soft)//3+h-1-i:continue
                    e=de+x+2*y-9-3*(h-1)
                    if e<0 or e%3:continue
                    p=e//3;tw=g+1+2*p
                req=tuple(a-b-tw for a,b in zip(mu,(5,3,1)));t=highest(cs,nu,p,req)
                if not t:continue
                for j in range(1+r//2):out[j,i,p]+=size*sg*cnt*t*reps(r,tau,j)
    assert all(v%fac==0 and v>=0 for v in out.values()),(soft,nu,h,out)
    return {key:v//fac for key,v in out.items() if v}
def main():
    src=R/'B7-cubic-section-character.json';base=json.loads(src.read_bytes());doc,UU,groups,edges=build();U={key(r['k'],r['w']):r['regular'] for r in base['rows']}
    reg={(v['n'],tuple(v['shape'])):v['regular'] for v in base['shapes']}
    allrows=[];mapcap={};new={}
    for (sf,m,N),dd in groups.items():
        if not any(U.get(s,0) for s in dd.values()):continue
        b={a:U.get(dd.get(a),0) for a in parts(N,m)};r=sf.count(2);n=m+3
        for nu in list(b):
            if not b[nu]:continue
            cap=min(b[a]//c for a in b if (c:=kostka(nu,a))) if m else b[()]
            if not cap:continue
            L=3*m-1+(2*sum(sf)-N)//3-sum(max(k-3,0) for k in sf)
            if not N and m:assert sf==(3,3,3)
            vals=rows(sf,nu,1) if (N or not m) else {(0,0,0):1}
            data=[];newcap=0
            for j in range(r//2+1):
                q=(L+r-j,L+j)+nu
                if min(q)<0 or any(a<b for a,b in zip(q,q[1:])):continue
                q=tuple(x for x in q if x);sec=reg.get((n,q),0) if m else hard_mult(3,q)
                if not sec:continue
                ms=sorted((i,p,c) for (jj,i,p),c in vals.items() if jj==j)
                d=sum(v for i,p,v in ms)
                if sf==(2,2,2,3) and not m:d=0 # Actual minimal 3222 even/standard decision, B5 NOTE 36.
                if d:
                    newcap+=d*(comb(r,j)-(comb(r,j-1) if j else 0))
                    data.append(dict(j=j,shape=q,regular=sec,rows=ms,copies=d))
            mapcap[sf,nu]=min(cap,newcap);allrows.append(dict(soft=sf,N=N,nu=nu,old=cap,upper=min(cap,newcap),data=data))
    its=[]
    while True:
        old=dict(U)
        for s in U:
            for dst,v in edges[s]:U[s]=min(U[s],U.get(dst,0)+v)
        for (sf,m,N),dd in groups.items():
            b={a:U.get(dd.get(a),0) for a in parts(N,m)}
            vs={q:min(mapcap.get((sf,q),0),min(b[a]//z for a in b if (z:=kostka(q,a)))) for q in b if b[q]}
            for a,s in dd.items():U[s]=min(U[s],sum(t*kostka(q,a) for q,t in vs.items()))
        its.append(sum(U.values()))
        if U==old:break
    out=[dict(**r,bose=U[key(r['k'],r['w'])]) for r in base['rows']]
    print('Bose patterns',sum(bool(r['bose']) for r in out),Counter(len(r['remaining']) for r in out if r['bose']), 'reduced',sum(r['bose']<r['regular'] for r in out),flush=True)
    p=R/'B7-bose-orbital-rows.json';p.write_text(json.dumps(dict(rows=out,modules=allrows,iterations=its,inputs={t.name:sha256(t.read_bytes()).hexdigest() for t in (Path(__file__),src,R/'B7_mixed_hard_census.py')}),separators=(',',':'))+'\n')
    print(sha256(p.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':main()
