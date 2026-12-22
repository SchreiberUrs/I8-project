"""Test the four-plane horizontal label bundles on the decomposable momentum row and the two chiral rulings."""
import four_plane_pencil_labels as origin
from four_plane_pencil_labels import *
from unittest.mock import patch
@cache
def pr(t):
    if not t:return 0,(0,0)
    if t==1:return None
    return 1,(t-1,1)
@cache
def terms0(n,nu,k):
    if k==4:return origin_sch(n,nu,k)
    h=max(nu,default=0);cut=1 if k==1 else 2;r=n-1-cut
    th=tuple(h-a for a in reversed(nu+(0,)*(r-len(nu))) if h>a)
    if cut==1:
        if n-1-sum(min(q,1) for q in th)<2:return None
    else:
        for m in range(1,n+1):
            for v in (1,2):
                if 2-v>m-1 or v>n-m:continue
                if n-m+v*(m-3+v)-sum(min(q,v) for q in th)<2:return None
    ans=[]
    for alp in product(*(range(min(a,cut)+1) for a in th)):
        if any(a<b for a,b in zip(alp,alp[1:])):continue
        a=tuple(v for v in alp if v);i=sum(a)
        if k==1:
            R=pr(h+i)
            if not R:continue
            d,L=R;ans.append((2*d-i,L,L,1,th,a,h%2))
        else:
            R=pr(2*h+i)
            if not R:continue
            d,L=R;T=tuple(h+sum(v>=j for v in a) for j in (1,2))
            ans.append((d-i,L if k==2 else T,T if k==2 else L,1,th,a,h%2))
    return ans
origin_sch=origin.sch
def solve(save):
    src=ROOT/'four-plane-pencil-labels.json';old=load(src)['rows'];keys=set();cases=[]
    with patch.object(origin,'sch',terms0):
        origin.prepare0.cache_clear()
        for n,j,m,mu,nu,o,L,U,v in old:
            if not U or L==U:continue
            mu=tuple(mu);nu=tuple(nu);items=[]
            for a,b in [(nu,())]+decompositions(nu):
                for k in (1,2,3):
                    z=prepare0(n,j,m,mu,a,k)
                    if z is None:continue
                    items.append((a,b,k,z));keys.update(v[1] for v in z)
            cases.append((n,j,m,mu,nu,L,U,items))
    atlas={(n,m,tuple(sh)):v for n,m,sh,v in load(TRACK/'A0020-gale-characters.json')['shapes']};miss=keys-set(atlas)
    if miss:
        menu={(n,m,mask(n,g)):(n,m,g) for n,m,g in miss}
        z=native([str(TRACK/'A0020Crossing.exe'),'gale'],cwd=ROOT,input=''.join(f'{n} {m} {h}\n' for n,m,h in menu),text=True,capture_output=True,check=True)
        for ln in z.stdout.splitlines():
            n,m,cy,h,v=ln.split();atlas.setdefault(menu[int(n),int(m),int(h)],{})[cy]=int(v)
    @cache
    def cross(key,sg,th,a,b):
        n=key[0];z=sum(factorial(n)//zc(c)*v*skew(th,a,c)*skew(b,(),c)*(-1)**(sg*(n-len(c))) for cy,v in atlas[key].items() for c in [tuple(map(int,cy))]);assert z>=0 and z%factorial(n)==0;return z//factorial(n)
    out=[];chg=[]
    for n,j,m,mu,nu,L,U,items in cases:
        l=L;u=U;det=[]
        for a,b,k,z in items:
            E=Counter()
            for t,key,sg,th,al,v in z:E[t]+=v*cross(key,sg,th,al,b)
            inc=0
            for t in range(min([0,*E.keys()]),0):inc=E[t]-inc;assert inc>=0
            v=E[0]-inc;assert v>=0
            lo=max(0,v-E[1]);u=min(u,v)
            if not b:l=max(l,lo)
            det.append([a,b,k,lo,v])
        assert l<=u
        out.append([n,j,m,mu,nu,L,U,l,u,det])
        if (l,u)!=(L,U):chg.append([n,j,m,mu,nu,L,U,l,u])
    data=dict(input_sha256={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),src,ROOT/'four_plane_pencil_labels.py')},rows=out,changed=chg)
    if save:(ROOT/'four-chiral-pencil-labels.json').write_text(json.dumps(data,separators=(',',':'))+'\n',encoding='ascii')
    print(len(out),len(chg),chg,flush=True)
if __name__=='__main__':solve('--save' in sys.argv)
