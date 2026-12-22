"""Four-plane Cauchy reconstruction on the original extreme low gravitino.
Test the nominally missing marked term against the old Spin3 cubic at a finite
spectator configuration before using any simultaneous four-soft coefficient."""
from A0011_velocity_source import central,make,cut,data,install,rays,read,W,bw
from A0010_modfast import fast,covariants
from A0010_3210_transpose import unpack
from collections import Counter
from functools import cache
from hashlib import sha256
from pathlib import Path
import inspect,json,numpy as np
F=central.F;P=F.P;j=3
@cache
def raw():
    arr=np.load(bw/'B6-3321-r0-c0.npy',allow_pickle=False);den=pow(840,-1,P)
    z=Counter()
    for k,w in arr:z[tuple(sorted(unpack(int(k))))]+=int(w)
    words=sorted({a for r in z for a in r});idx={w:i for i,w in enumerate(words)}
    terms={tuple(idx[k] for k in q):v for q,v in z.items()}
    l=sorted({w[:2] for w in terms});r=sorted({w[2:] for w in terms});li={q:i for i,q in enumerate(l)};ri={q:i for i,q in enumerate(r)}
    C=np.zeros((len(l),len(r)),np.int64)
    for q,v in terms.items():C[li[q[:2]],ri[q[2:]]]+=v*den%P
    return words,[l,r],C%P
def project(L,R,row,p,s,test):
    w,pp,C=test;x=central.minors(j,i_current,row,s,w);u=central.pull(x,pp,C)
    h=fast(covariants(L,R))
    return F.mul(F.mul(h,u[:,None,:]).sum(axis=-1)%P,F.const(p).v)
def const_sc(t,ss):return [t]+list(map(F.const,ss))
def fi(rs,xi,t,ss,z):
    angles=[F.const(k) for k in xi];angles[0]+=z
    return data(rs,angles,const_sc(t,ss),0,F.const(0),F)
def direct(ss,rs=None,xi=None):
    global i_current
    install();rs=rays() if rs is None else rs;xi=central.XI if xi is None else xi
    F.setring((2,));t=F.var(0);src,base=fi(rs,xi,t,ss,0);s1,b1=fi(rs,xi,t,ss,1)
    z0=np.zeros((3,2),np.int64);z1=z0.copy();detail=[]
    for i in range(7):
        if i==j:continue
        i_current=i;m=cut.mass(src[0],base[i]);slope=cut.mass(s1[0],b1[i])-m
        if not F.h(m) or not F.h(slope):raise ValueError(('nonunit',i))
        z=-m/slope;vs,bs=fi(rs,xi,t,ss,z);assert not cut.mass(vs[0],bs[i])
        p=vs[0][:,0];a,b=bs[i].T;h=next(k for k in (0,1) if F.h(p[k]));rho=a[h]/p[h]
        assert F.h(rho) and np.array_equal(p*rho,a)
        c=b*rho;d=vs[0][:,1];keep=[k for k in range(7) if k not in (j,i)]
        L=np.column_stack((p,c+d*t,*[u for k in keep for u in bs[k].T]));assert not np.any(L@cut.JL@L.T)
        R,K=F.dar(L,cut.JL);dest=np.column_stack((cut.JL@L.T,K))
        def row(k,h,unused=False):
            u=np.zeros(12,dtype=object);cub=0
            if k==j:cub=int(h==0);u[h]=1
            elif k==i:
                if h==0:cub=-1/rho
                else:u[1]=rho
            else:u[2+2*keep.index(k)+h]=1
            return np.concatenate(([cub],u@dest))
        pre=-(c@cut.O@d)**2/m
        v=project(L,R,row,pre,1,raw())
        z0=(z0+v)%P;z1=(z1+F.mul(v,(1/z).v[:,None]))%P
        detail.append([i,int(z.v[0]),v.tolist()])
    return z0,z1,detail
def coherent(ss,th,d,rs=None,xi=None):
    global i_current
    rs=rays() if rs is None else rs;xi=central.XI if xi is None else xi
    src=inspect.getsource(cut.frame);a=src.index('    F.setring(shape)');b=src.index('    v,w=',a)
    new="""    F.setring((1,));t=F.var(0);src,base=fi(rs,xi,t,ss,0)
    sc={3+k:s for k,s in enumerate(const_sc(t,ss))};s=sc[i] if soft else F.const(1)
"""
    fr=make(cut.frame,[(src[a:b],new),('if g);u[idx]','if F.h(g));u[idx]')],dict(fi=fi,F=F,ss=ss,const_sc=const_sc))
    v=np.zeros(2,np.int64)
    for i in range(7):
        if i==j:continue
        i_current=i
        L,R,rr,p,s=fr(j,i,4,th,xi,rs,d)
        a=project(L,R,rr,p/s**3,s,central.detector(0,'psi0'))
        v=(v+a[1])%P
    return v
def main():
    from A0010_rank_batch import DIRS
    ss=(2,3,5);a,b,rec=direct(ss)
    xs=[];ys=[]
    for th in (0,1,-1,2,-2,3,-3,4,5):
        for d in DIRS:
            try:v=coherent(ss,th,d)
            except (ValueError,ZeroDivisionError,StopIteration,AssertionError):continue
            break
        else:continue
        xs.append(th);ys.append(v)
        if len(xs)==5:break
    from flint import nmod_mat
    M=nmod_mat([[k**j for j in range(4)] for k in xs[:4]],P);Y=nmod_mat([v.tolist() for v in ys[:4]],P);C=M.inv()*Y
    assert nmod_mat([[xs[4]**j for j in range(4)]],P)*C==nmod_mat([ys[4].tolist()],P)
    return dict(ss=ss,raw_minimal=a[1].tolist(),raw_first_derivative=b[2].tolist(),coherent_cubic=[int(C[3,i]) for i in range(2)],angles=xs,root_data=rec)
if __name__=='__main__':print(json.dumps(main(),indent=1))

