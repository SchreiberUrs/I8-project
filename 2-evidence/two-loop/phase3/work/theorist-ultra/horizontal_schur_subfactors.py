"""Horizontal Schur subfactors with the remaining velocity labels retained as a crossed spectator."""
from even_three_plane_horizontal import *
@cache
def decompositions(nu):
    out=[];m=sum(nu)
    for j in range(1,m):
        for p in parts(j):
            a=p[::-1]
            if any(i>=len(nu) or v>nu[i] for i,v in enumerate(a)):continue
            for q in parts(m-j):
                b=q[::-1]
                if any(i>=len(nu) or v>nu[i] for i,v in enumerate(b)):continue
                c=sum(F(character(nu,tuple(sorted(u+v)))*character(a,u)*character(b,v),zc(u)*zc(v)) for u in parts(j) for v in parts(m-j))
                assert c.denominator==1 and c>=0
                if c:out.append((a,b))
    return out
@cache
def spec(n,g,th,a,sg,ext):
    z=sum(factorial(n)//zc(c)*v*skew(th,a,c)*skew(ext,(),c)*(-1)**(sg*(n-len(c))) for c,v in signavg(n,g).items())
    assert z>=0 and z%factorial(n)==0;return z//factorial(n)
@cache
def bound(n,b,d,nu,ext,method):
    e=Counter()
    for shift,p,q,th,a,sg,m in termlist(n,nu,method):
        if n%2:
            z=bott(n,d,b,p,q)
            if z and shift+z[0]<=0:e[shift+z[0]]+=m*spec(n,z[1],th,a,sg,ext)
        else:
            z=even_bott(n,d,b,p,q)
            if z and shift+z[0]<=0:e[shift+z[0]]+=m*sum(spec(n,g,th,a,sg,ext) for g in z[1])
    r=0
    for j in range(min(e.keys(),default=0),0):r=e[j]-r;assert r>=0
    assert e[0]>=r;return e[0]-r
def run(save):
    odd=ROOT/'three-plane-pencil-velocity.json';even=ROOT/'even-three-plane-horizontal.json';out=[]
    rr={v['n']:[(a,b,c) for a,b,prev,p,q,c,*_ in v['rows'] if c] for v in json.loads(odd.read_bytes())['rows']}
    for v in json.loads(even.read_bytes())['rows']:rr[v['n']]=[(a,b,c) for a,b,c,u,*_ in v['rows'] if c]
    for n in sorted(rr):
        old=Counter();new=Counter();rows=[]
        for nu,b,L in rr[n]:
            nu=tuple(nu);b=tuple(b);j=sum(nu);ans=L;win=None
            for a,ext in decompositions(nu):
                for met in ('all','pencil1','pencil2','flag1','flag2'):
                    val=bound(n,b,12-j,a,ext,met)
                    if val<ans:ans=val;win=(a,ext,met)
                    if not ans:break
                if not ans:break
            old[j]+=L;new[j]+=ans;rows.append([nu,b,L,ans,win])
        print(n,dict(old),dict(new),flush=True);out.append(dict(n=n,rows=rows,previous=old,after=new))
    z=dict(input_sha256={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),odd,even,ROOT/'even_three_plane_horizontal.py',ROOT/'three_plane_pencil_velocity.py')},rows=out)
    if save:(ROOT/'horizontal-schur-subfactors.json').write_text(json.dumps(z,separators=(',',':'))+'\n',encoding='ascii')
if __name__=='__main__':run('--save' in sys.argv)
