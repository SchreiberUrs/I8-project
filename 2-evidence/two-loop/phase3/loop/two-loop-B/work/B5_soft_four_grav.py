"""Direct physical cohomology on four maximal k=3 soft rays, including Bose."""
from B5_soft_sixscreen import *
from B5_soft_clifford_modules import masks,sg
def nspace(M):
    a,cs,_=rr(M,P);fs=sorted(set(range(M.shape[1]))-set(cs));z=np.zeros((M.shape[1],len(fs)),np.int64)
    z[fs]=eye(len(fs));z[cs]=-a[:,fs]%P
    return z
@cache
def leg(k,d,group):
    assert k=='large'
    a,q,ws=extops(d);n=len(ws);missing=mod if group==7 else six
    if d<=1:C=eye(n)
    elif d<=4:
        T=missing(k,d-2).C
        j0={m:i for i,m in enumerate(masks(8,8-d))}
        h=np.array([sg(j,255^j)*T[j0[255^j]] for j in masks(8,d)],np.int64).T
        C=nspace(h)
    else:C=np.zeros((n,0),np.int64)
    class M:pass
    out=M();out.C=C
    _,cs,rs=rr(C,P);back=inv(C[rs]) if cs else np.zeros((0,0),np.int64)
    def extract(y):
        z=back@y[rs]%P
        assert not np.any((C@z-y)%P)
        return z
    out.extract=extract;out.weights=np.array([ws[np.flatnonzero(c)[0]] for c in C.T],int).reshape(-1,3)
    out.A={o:extract(a[o]@C) for o in ((0,1,2,3,4,5) if group==7 else (1,2,4,5))}
    out.rawD=q
    return out
class Phys(Fibre):
    def __init__(self,group):
        super().__init__(group);self.m=lambda k,d:leg(k,d,group)
    def conf(self,g):
        return [d for d in product(range(5-g),repeat=4) if sum(d)==4-g and max(d)<=(2 if self.group==7 else 4)]
    @cache
    def base(self,g):
        width=0;ss={}
        for d in self.conf(g):
            x=self.eval(d,g);ss[d]=slice(width,width+x.shape[1]);width+=x.shape[1]
        return width,ss
    def outgoing(self,g):
        n,ss=self.base(g);out={}
        for d,s in ss.items():
            x=self.eval(d,g)
            if not x.shape[1]:continue
            ms,ds,_=self.data(d)
            for i,deg in enumerate(d):
                if not deg:continue
                e=list(d);e[i]-=1;e=tuple(e)
                lo=self.m('large',deg-1);hi=ms[i]
                A=lo.extract((hi.rawD[0]+hi.rawD[7])@hi.C)
                mats=[eye(l) for l in ds];mats[i]=A
                q=((-1)**sum(d[:i]))*prod_apply(mats,ds,x)%P
                if e not in out:out[e]=np.zeros((len(q),n),np.int64)
                out[e][:,s]=q
        return out
    def sym(self,g):
        from itertools import permutations
        n,ss=self.base(g);J=np.zeros((n,n),np.int64)
        for d,s in ss.items():
            x=self.eval(d,g)
            if not x.shape[1]:continue
            ds=self.data(d)[1]
            for p in permutations(range(4)):
                e=tuple(d[i] for i in p)
                sign=(-1)**sum(d[i]*d[j] for h,i in enumerate(p) for j in p[h+1:] if i>j)
                y=sign*x.reshape(*ds,-1).transpose(*p,4).reshape(x.shape)
                J[ss[e],s]+=msolve(self.eval(e,g),y%P)
        J%=P;_,js,_=rr(J,P)
        return J[:,js]
def run(grp=7):
    H=Phys(grp);ns=[];bs=[];r=[];br=[]
    for g in (0,1,2):
        n,_=H.base(g);B=H.sym(g);ns.append(n);bs.append(B.shape[1])
        if g<2:
            D=H.outgoing(g);r.append(n-kernel(D.values(),n).shape[1])
            br.append(B.shape[1]-kernel([x@B%P for x in D.values()],B.shape[1]).shape[1])
    print('group',grp,'labelled',ns,r,ns[1]-sum(r),'Bose',bs,br,bs[1]-sum(br),flush=True)
if __name__=='__main__':
    assert K==('large',)*4
    run();run(5)
