"""Bound the two eigenspaces of the crossed maximal-minor kernel by twining every Bott term."""
from simplex_lower_price import *
from A0022_rank_three import chars,exterior
from A0020_gale_terms import standardize
from A0020_fourdim import parts,zc
from A0012_physical_spin11 import primitive,primes
from math import factorial
from itertools import product
from functools import cache
from collections import Counter
import numpy as np

def en_terms(n,mu):
    for i in range(n-4):
        for j in range(i//2+1):
            v=(i-j,j);w=(8-v[1],8-v[0],*mu,v[0],v[1])
            e=tuple(a+n-1-h for h,a in enumerate(w))
            if len(set(e))<n:continue
            deg=sum(a<b for h,b in enumerate(e) for a in e[:h])
            if deg>i:continue
            gamma=tuple(a-n+1+h for h,a in enumerate(sorted(e,reverse=True)))
            assert all(a+b==8 for a,b in zip(gamma,reversed(gamma)))
            yield deg-i,i,j,gamma

def foldshape(gamma):return tuple(a-4 for a in gamma[:len(gamma)//2] if a>4)
def twined(cases,G,p,spectator=exterior):
    # Average the folded A-type character of A20 with a spectator exterior character.
    rt=np.array([pow(primitive(G,p),i,p) for i in range(G)],np.int64)
    out=Counter()
    ns=sorted(set(n for n,sh,k in cases))
    for n in ns:
        subset=sorted((sh,k) for nn,sh,k in cases if nn==n)
        shs={sh for sh,k in subset};bound=max((max(sh,default=0)+len(sh)+1 for sh in shs),default=1)
        assert all(G>sum(sh) for sh in shs)
        for cy in parts(n):
            num=sum(x%2==0 for x in cy)
            coords=np.array(list(product(range((G+1)//2),repeat=num)),np.int64).T
            b=coords.shape[1];wt=np.prod(1+(coords!=0).astype(np.int64),axis=0,dtype=np.int64)
            assert int(wt.sum())==G**num
            hh=np.zeros((bound+1,b),np.int64);hh[0]=1;ix=0
            for length in cy:
                if length%2:
                    sign=1 if n%2 else -1
                    for a in range(length,bound+1):hh[a]=(hh[a]+sign*hh[a-length])%p
                else:
                    step=length//2;sign=1 if n%2 else (-1)**step
                    for f in (1,-1):
                        v=sign*rt[f*coords[ix]%G]
                        for a in range(step,bound+1):hh[a]=(hh[a]+v*hh[a-step])%p
                    ix+=1
            if n%2:
                for j in range(bound,0,-1):hh[j]=(hh[j]-hh[j-1])%p
            else:
                for j in range(1,bound+1):hh[j]=(hh[j]+hh[j-1])%p
            @cache
            def determinant(rows,cols):
                if not rows:return np.ones(b,np.int64)
                # First integer of a row is its original position, second its shifted weight.
                i,a=rows[0];ans=np.zeros(b,np.int64)
                for j,c in enumerate(cols):
                    u=a+c;v=a-c-(0 if n%2 else 2)
                    x=(hh[u] if u>=0 else 0)+(1 if n%2 else -1)*(hh[v] if v>=0 else 0)
                    ans+=(-1)**j*(x*determinant(rows[1:],cols[:j]+cols[j+1:])%p)
                return ans%p
            vals={}
            for sh in shs:
                x=determinant(tuple((i,s-i) for i,s in enumerate(sh)),tuple(range(len(sh))))
                den=(2 if n%2 and sh else 1)*zc(cy)*G**num
                vals[sh]=int((x*wt).sum())*pow(den,-1,p)%p
            for sh,k in subset:out[n,sh,k]=(out[n,sh,k]+vals[sh]*spectator(cy,k))%p
            determinant.cache_clear()
    return out

def run(save):
    raw=load(TRACK/'A0022-rank-three-syzygies.json')['rows'];label=load(TRACK/'A0020-label-parity.json')['rows']
    atlas0={(n,tuple(mu)):abs(z) for n,mu,L,z,*rest in label};keys=set();cases=set();allterms={}
    for n,m,mu,L,I,S,diag,neg,r,D,*_ in raw:
        mu=tuple(mu)
        if m!=6 or mu!=tuple(8-a for a in reversed(mu)):continue
        tt=list(en_terms(n,mu));allterms[n,mu]=tt;cases.add((n,foldshape((10,10,*mu,-2,-2)),0))
        for deg,i,j,g in tt:
            k,sg=standardize(g);keys.add(k);cases.add((n,foldshape(g),4+i))
    from A0020_gale_chars import mask
    from subprocess import run as native
    atlas={(n,m,tuple(sh)):t for n,m,sh,t in load(TRACK/"A0020-gale-characters.json")["shapes"]}
    extra=sorted(keys-set(atlas))
    if extra:
        wanted={(n,m,mask(n,sh)):(n,m,sh) for n,m,sh in extra}
        inp="".join(f"{n} {m} {code}\n" for n,m,code in wanted)
        proc=native([str(TRACK/"A0020Crossing.exe"),"gale"],cwd=ROOT,input=inp,text=True,capture_output=True)
        if proc.returncode:raise RuntimeError(proc.stderr)
        for ln in proc.stdout.splitlines():
            n,m,cy,code,v=ln.split();key=wanted[int(n),int(m),int(code)]
            atlas.setdefault(key,{})[cy]=int(v)
    @cache
    def unsigned(k,sg,i):
        n=k[0];s=0
        for cy,v in atlas[k].items():
            c=tuple(map(int,cy));s+=factorial(n)//zc(c)*v*(-1)**(sg*(n-len(c)))*exterior(c,4+i)
        assert s>=0 and s%factorial(n)==0;return s//factorial(n)
    maxbound=max(max(x[2] for x in label),max(unsigned(*standardize(g),i) for tt in allterms.values() for _,i,j,g in tt))
    G=23;mod=1;ans=Counter();ps=[]
    for p in primes(G):
        r0=twined(cases,G,p);ps.append(p)
        for k in cases:ans[k]+=mod*((r0[k]-ans[k])*pow(mod,-1,p)%p)
        mod*=p
        if mod>2*maxbound:break
    pp=next(primes(29));control=twined(cases,29,pp)
    for k,a in ans.items():
        if a*2>mod:ans[k]-=mod
        assert abs(ans[k])<=maxbound and ans[k]%pp==control[k]
    out=[]
    for n,m,mu,L,I,S,diag,neg,r,D,*_ in raw:
        mu=tuple(mu)
        if (n,mu) not in allterms:continue
        assert abs(ans[n,foldshape((10,10,*mu,-2,-2)),0])==atlas0[n,mu]
        tt=allterms[n,mu];e=Counter();abs_trace=0;terms=[]
        for d,i,j,g in tt:
            k,sg=standardize(g);dim=unsigned(k,sg,i);tr=ans[n,foldshape(g),4+i]
            assert abs(tr)<=dim and (dim+tr)%2==0,(n,mu,g,dim,tr)
            terms.append([d,i,j,g,dim,tr]);e[d]+=dim;abs_trace+=abs(tr)
        assert e[0]==diag and all(e[dd]==vv for dd,vv,rr in neg)
        avail=diag-r;U=min(D,(avail+min(avail,abs_trace))//2)
        out.append(dict(arity=n,shape=mu,available=avail,kernel_cap=D,absolute_trace_sum=abs_trace,parity_cap=U,terms=terms))
    for name in ('A0020_label_parity.py','A0022_rank_three.py','A0020Crossing.cs','A0022_rank_three_syzygies.py'):
        pins[name]=sha256((TRACK/name).read_bytes()).hexdigest()
    pins[Path(__file__).name]=sha256(Path(__file__).read_bytes()).hexdigest()
    z=dict(input_sha256=pins,sectors=out,grid=G,primes=ps,second_grid=[29,pp],reconstruction_bound=maxbound,checked_body_traces=len(atlas0),terms=sum(len(v['terms']) for v in out))
    if save:(ROOT/'en-kernel-twining.json').write_text(json.dumps(z,indent=2)+'\n',encoding='ascii')
    print('body controls',len(atlas0),'terms',z['terms'],'tightened parity caps',sum(v['parity_cap']<v['kernel_cap'] for v in out))
    print([(v['shape'],v['available'],v['absolute_trace_sum'],v['parity_cap']) for v in out if v['arity']==9])
if __name__=='__main__':run('--save' in sys.argv)
