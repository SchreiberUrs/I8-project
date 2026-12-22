"""Even orthogonal Bott groups for direct, line, and pencil constraints on horizontal three-plane moments."""
from three_plane_pencil_velocity import *
def assoc(n,g):
    first=n-len(g)
    return tuple((g[i] if i<len(g) else 1) for i in range(first))
@cache
def even_bott(n,d,beta,p,q):
    r=n//2;s=n-4;f=reduced(s,beta);double=len(f)==s//2 and f[-1]>0
    w=(d-q,d-p)+f+(0,)*(r-2-len(f));x=tuple(a+r-1-i for i,a in enumerate(w))
    if len(set(abs(t) for t in x))<r:return None
    k=sum((x[i]-x[j]<0)+(x[i]+x[j]<0) for i in range(r) for j in range(i+1,r))
    yy=sorted(map(abs,x),reverse=True);g=tuple(t-r+1+i for i,t in enumerate(yy));g=tuple(z for z in g if z)
    if len(g)==r:
        assert double
        return k,(g,),(g,)
    other=assoc(n,g)
    if double:return k,(g,other),(g,other)
    det0=len(beta)>s//2
    # At zero last coordinate, folding D_r to C_(r-1) replaces each pair of sign-reversal roots by one.
    change=sum(t<0 for t in x)%2;actual=other if det0^change else g
    return k,(actual,),(g,other) if change or any(t<0 for t in x) else (actual,)
@cache
def termlist(n,nu,method):
    k=3 if method=='all' else int(method[-1]);s=n-1-k;h=max(nu,default=0)
    th=tuple(h-x for x in reversed(nu+(0,)*(s-len(nu))) if x<h);out=[]
    for al in product(*(range(min(v,k)+1) for v in th)):
        if any(x<y for x,y in zip(al,al[1:])):continue
        a=tuple(v for v in al if v);i=sum(a)
        if method.startswith('pencil'):
            R=relative(k,h,a)
            if R is None or R[0]>i:continue
            v=[(R[0],p,q,m) for p,q,m in plethysm(R[1])]
        elif method=='all':v=[(0,p+3*h,q+3*h,m) for p,q,m in sym2steps(a)]
        elif k==1:v=[(0,0,2*h+2*i,1)]
        else:v=[(0,h+i-j,3*h+i+j,1) for j in range(sum(t==2 for t in a),len(a)+1)]
        out.extend((u-i,p,q,th,a,h%2,m) for u,p,q,m in v)
    return out
@cache
def ceiling(n,b,nu,method):
    d=12-sum(nu);e=Counter();roof=0
    for shift,p,q,th,a,sign,m in termlist(n,nu,method):
        o=even_bott(n,d,b,p,q)
        if o is None or o[0]+shift>0:continue
        t=o[0]+shift;cs=[cross(n,g,th,a,sign) for g in o[1]];v=sum(cs)
        # In the split-to-unpaired case both extensions occur, and the ordinary bound is exact.
        opt=cs if o[1]==o[2] else [cross(n,g,th,a,sign) for g in o[2]]
        lo=hi=v
        if o[1]!=o[2]:lo=min(opt);hi=max(opt)
        e[t]+=v*m;roof+=(-1 if t%2 else 1)*m*(lo if t%2 else hi)
    inc=0
    for k in range(min(e.keys(),default=0),0):inc=e[k]-inc;assert inc>=0,(n,b,nu,method,k,e)
    exact=e[0]-inc;assert 0<=exact<=roof,(n,b,nu,method,e,roof)
    return exact,roof
def run(save):
    sources=[ROOT/x for x in ('ordinary-site-bounds.json','horizontal-balanced-curves.json','horizontal-six-curve.json')];old=json.loads(sources[0].read_bytes())['rows'];out=[]
    for n in (6,8):
        s=n-4;limit=12*s//(s+3);bb=[b for b in partitions_box(s,8) if not sum(b)%2 and len(b)+sum(q>=2 for q in b)<=s]
        rows=[];cx=Counter();con=Counter();unknown=0
        for j in range(limit+1):
            for v in parts(j):
                nu=v[::-1]
                if len(nu)>s:continue
                for b in bb:
                    if 12-j<(reduced(s,b)+(0,))[0]:continue
                    g=even_bott(n,12-j,b,0,0);assert g and g[0]==0
                    base=sum(cross(n,sh,nu,(),0) for sh in g[1])
                    if not base:continue
                    caps=[ceiling(n,b,nu,m) for m in ('all','flag1','flag2','pencil1','pencil2')]
                    c=min(base,*(v[0] for v in caps));u=min(base,*(v[1] for v in caps));assert c<=u
                    if u:rows.append([nu,b,c,u,base,caps]);cx[j]+=c;con[j]+=u;unknown+=c!=u
        assert {tuple(b):u for nu,b,c,u,*_ in rows if not nu}=={tuple(b):L for b,d,L,m in next(v['shapes'] for v in old if v['n']==n)}
        out.append(dict(n=n,rows=rows,folded=cx,sign_independent=con))
        print(n,len(rows),dict(cx),dict(con),'different',unknown,flush=True)
    data=dict(input_sha256={p.name:sha256(p.read_bytes()).hexdigest() for p in [*sources,Path(__file__),ROOT/'three_plane_pencil_velocity.py']},rows=out)
    if save:(ROOT/'even-three-plane-horizontal.json').write_text(json.dumps(data,separators=(',',':'))+'\n',encoding='ascii')
if __name__=='__main__':run('--save' in sys.argv)
