"""First-higher 3111 raised-low gravitino on B7's determining physical flags.
The strict four-plane marked derivative permits a holomorphic low contour,
while keeping all five exterior sectors of the non-extreme daughter."""
from A0011_low_mhv import frames,br,unpack,central,rays,read,W,bw,np,Q
from A0011_3330_low_Q import setup,J,X,exterior,smul,controls,digest
from A0010_allpull import V
from B6_exact_pull import pull
from A0010_resume import robust
from functools import cache
from itertools import combinations
from collections import Counter
from contextlib import redirect_stdout
from io import StringIO
from pathlib import Path
from math import lcm
import json,sys
@cache
def rows(kind,b):
    r=Counter()
    z=np.load(bw/f'B6-3111-r{kind}-c0.npy')
    for key,val in z:
        words=unpack(int(key))
        assert len({x.bit_count() for x in words})==1
        if words[0].bit_count()!=2+b:continue
        r[tuple(sorted(words))]+=int(val)
    r={k:v for k,v in r.items() if v}
    if not r:return [],None,None
    words=sorted(set(k for ws in r for k in ws));idx={k:i for i,k in enumerate(words)}
    ls=sorted({w[:2] for w in r});rs=sorted({w[2:] for w in r});K=np.zeros((len(ls),len(rs)),object)
    for k,c in r.items():K[ls.index(k[:2]),rs.index(k[2:])]+=c
    return words,[np.array([[idx[k] for k in x] for x in s]).T for s in (ls,rs)],K
def geometry(i,beta,rs,balanced,F=J,ss=None):
    if ss is None:ss=[F.var(0),F.const(0),F.var(1),F.var(2)]
    t=ss[0];si=ss[i-3] if i>=3 else F.const(1);xi=central.XI
    from types import FunctionType
    fr=FunctionType(frames.__code__,dict(frames.__globals__,F=F))
    def geom(z):
        if balanced:return fr(ss,rs,xi,z,beta)
        ls=[np.array([F.const(1),F.const(0)],object) for _ in range(3)]
        ls+= [np.array(ell,object) for ell in [(xi[0]+z,1+z*beta),*[(v,1) for v in xi[1:]]]]
        for h in (0,1):
            for l,q,s in zip(ls[3:],rs,ss):ls[h]=ls[h]-l*(q[h]*s)
        return ls,[(1,0),(0,1),(-1,-1),*rs]
    def ang(z):
        l,r=geom(z);return br(l[3],l[i])
    a=ang(F.const(0));p=ang(F.const(1));m=ang(F.const(-1));B=(p-m)/2;A=(p+m)/2-a;assert F.h(B)
    z=-a/B
    for _ in range(5):z-=ang(z)/(B+2*A*z)
    assert not ang(z) and F.h(z)
    l,r=geom(z);h=next(k for k in range(2) if F.h(l[3][k]));rho=F.const(l[i][h])/l[3][h]
    assert all(not(p-rho*q) for p,q in zip(l[i],l[3]))
    rt=[tuple(F.const(x)*(ss[j-3] if j>=3 else 1) for x in q) for j,q in enumerate(r)]
    keep=[j for j in range(7) if j not in (3,i)];ls=[l[3]]+[l[j] for j in keep]
    ts=[tuple(u+rho*v for u,v in zip(rt[3],rt[i]))]+[rt[j] for j in keep]
    from A0010_modcut import four,JL
    L=np.column_stack([four(p,q) for p,q in zip(ls,ts)]);assert not np.any(L@JL@L.T)
    R,K=F.dar(L,JL);dd=np.column_stack((JL@L.T,K));x=np.zeros((14,13),object)
    x[6,0]=x[6,1]=x[7,2]=1;x[2*i,0]=-1/rho;x[2*i+1,2]=rho
    for n,j in enumerate(keep):x[2*j:2*j+2,3+2*n:5+2*n]=np.eye(2,dtype=int)
    pre=-si*rho**2*br(r[3],r[i])/(z*(B+2*A*z))
    return L,R,np.column_stack((x[:,0],x[:,1:]@dd)),pre,z
def word_ids(w):
    return (0,2,5,*[6+k for k in range(8) if w>>k&1])
def exact(i,beta,rs,balanced=True,higher=True):
    target=(2 if higher else 1,2,2);J.setring(target);L,R,D,pre,z=geometry(i,beta,rs,balanced)
    if higher:pre=pre/z
    cs=J.coords;lk={h:i for i,h in enumerate(cs)};arr,d=X.pack(D);pref,dp=X.pack(np.array([pre],object));ww=[[None]*3 for _ in range(2)];ds=[[1]*3 for _ in ww]
    for b in range(5):
        groups=[rows(r,b) for r in range(2)];words=sorted({w for ls,_,_ in groups for w in ls})
        if not words:continue
        inds=[word_ids(w) for w in words];ss=list(combinations(range(9),5+b))
        vv=exterior(arr[:,np.array(inds),:])[:,:,[ss.index((0,1,2,3,4,*[a+5 for a in ab])) for ab in combinations(range(4),b)]]
        if b==3:vv=(vv[:,:,::-1]*np.array([1,-1,1,-1]))@np.array(V.J.K.JR,object)
        g=min(b,4-b);den=4*840*dp*d**(4*(5+b))
        for r,(ws,pp,K) in enumerate(groups):
            if not ws:continue
            v=smul(pull(vv[:,[words.index(w) for w in ws]],pp,K),pref)
            if not np.any(v):continue
            joint=lcm(int(den),int(ds[r][g]));v=v*(joint//den)
            if ww[r][g] is not None:v+=ww[r][g]*(joint//ds[r][g])
            ds[r][g]=joint;ww[r][g]=v
    contract=setup();out=[]
    for weights,dens in zip(ww,ds):
        hits=[q for h,q in enumerate(cs) if any(w is not None and np.any(w[h]) for w in weights)]
        if not hits:out.append(['0']*9);continue
        lo=tuple(map(min,zip(*hits)));cap=tuple(a-b for a,b in zip(target,lo));J.setring(cap);ix=[lk[q] for q in J.coords]
        wi=[lk[tuple(a+b for a,b in zip(q,lo))] for q in J.coords]
        def cv(A):return np.array([J.Q(tuple(x.v[h] for h in ix)) if isinstance(x,J.Q) else x for x in A.flat],object).reshape(A.shape)
        with redirect_stdout(StringIO()):v=contract(cv(L),cv(R),[(cap,[w[wi] if w is not None else None for w in weights],dens)])[0]
        out.append(list(map(str,v)))
    return out
def main():
    controls();flags=read(bw/'B7-hard-flags.json');rs0=central.FLAGS[0];q=W/'A0011-3111-low-spinor.json'
    sig={p.name:digest(p) for p in (Path(__file__),W/'A0011_3330_low_Q.py',W/'A0011_low_mhv.py',
       bw/'B6-3111-r0-c0.npy',bw/'B6-3111-r1-c0.npy',bw/'B7-hard-flags.json',bw/'B6_Q_orbit_project.py')}
    z=read(q) if q.exists() else dict(inputs=sig,roots={});assert z['inputs']==sig
    paths=[rs0]+[[a,(2,3),b,c] for a,b,c in ([(y,-x) for x,y in f] for f in flags['3111/1+']['flags'])]
    def save():
        tmp=q.with_suffix('.partial');tmp.write_text(json.dumps(z,separators=(',',':')));robust(tmp,q)
    for j,rs in enumerate(paths):
        for beta in ((1,) if not j else (1,-2)):
            s=np.zeros((2,9),object)
            for i in (0,1,2,5,6):
                controls();key=f'{j}/{beta}/{i}'
                if key not in z['roots']:
                    z['roots'][key]=exact(i,beta,rs,bool(j),bool(j));save();print(key,flush=True)
                s+=np.array([[Q(x) for x in v] for v in z['roots'][key]],object)
            if j==0:
                old=read(bw/'B6-3111-rational-dual-0.json')['summary']['3']
                assert s.tolist()==[[Q(a) for a in r[0]] for r in old],(s,old)
            if beta==1:prior=s
            else:assert np.array_equal(prior,s),(j,prior,s)
        z.setdefault('summary',{})[str(j)]=[[str(a) for a in v] for v in s];save()
    z['parity_readings']={k:[[str(2*Q(x)+(1 if k=='odd' else -1)*Q(y)) for x,y in zip(*z['summary'][str(j)])] for j in inds] for k,inds in [('even',range(1,5)),('odd',range(1,3))]};save()
if __name__=='__main__':main()
