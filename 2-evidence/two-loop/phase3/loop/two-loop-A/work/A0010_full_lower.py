"""Contract the full b=2 part of the 3330 boundary detector with the two
actual sextic lower choices h0,h1. Their raw odd and envelope sectors
vanish. One marked soft-high emitter at a time; soft pole positions and
normal jets use Q[t,s]/(t^2,s^4). Highest spin components at the marked
leg are lowered by varying its coherent spinor; the other two high slots
are retained through graph degree two each before the trace.
"""
from A0010_sew import F,np,V,J,O,pf,momentum,mat,controls,json,Path
from A0010_trace import weight
from A0010_angular import angular_vector,solve3,four
import A0010_rect as R
from itertools import combinations,product,permutations
from functools import cache
from math import lcm
from time import process_time
E=np.eye(12,dtype=int).astype(object);JL=np.kron(np.eye(6,dtype=int),J);AB=list(combinations(range(4),2))
def det3(A,b):
    for I in combinations(range(4),3):
        m=A[list(I)];d=R.det(m)
        if R.h(d):
            out=[]
            for j in range(3):
                z=m.copy();z[:,j]=b[list(I)];out.append(R.det(z)/d)
            assert np.array_equal(A@out,b)
            return out
    raise ValueError('angular frame')
def geometry(j,i,theta,xi,low,dirs,rs):
    other=[k for k in (3,4,5) if k!=j];soft=i in other
    R.D=3 if soft else 0;t=R.variable(1,0);s=R.variable(0,1) if soft else R.const(0)
    ell=[(F(c),F(1)) for c in xi]+[(F(0),F(1))];rt=[tuple(map(F,p)) for p in rs]
    core=[four((1,0),u) for u in [(1,0),(0,1),(-1,-1)]]
    src=[four(l,u) for l,u in zip(ell,rt)];v,w=(src[j-3]@mat([[1,0],[theta,1]])).T
    u=angular_vector(v,dirs);lowb=src[-1].copy();lowb[:,1]*=F(low)
    refs=(2,6);coeff=[];rr=[]
    for b in (core[2],lowb):
        a,c=b.T;f,g=v@O@a,v@O@c;rr.append(f*c-g*a);coeff.append((f,g))
    comp=solve3(np.column_stack((*rr,v)),-u)
    base=[b.copy() for b in core]+[b.copy() for b in src];sl=[0*b for b in base]
    for k,h in enumerate((core[2],lowb)):sl[refs[k]]=np.outer(v,coeff[k])*comp[k]
    for k in (3,4,5,6):
        scale=t if k==j else s if soft and k==i else R.const(low) if k==6 else R.const(0)
        for n in (0,1):base[n][:,0]-=src[k-3][:,0]*(scale*rt[k-3][n])
        base[k][:,1]=src[k-3][:,1]*scale
    def fram(k,z):return base[k]+sl[k]*(t*z)
    def emitter(z):return src[i-3] if soft else fram(i,z)
    def mass(z):return pf(momentum(np.column_stack((v,w+u*z)))+momentum(emitter(z)))
    m=mass(0);d=mass(1)-m
    if not R.h(d) or not R.h(m):raise ValueError('singular angular chart')
    z=-R.const(m)/d;bi=emitter(z);_,k0,k1=det3(np.column_stack((v,bi)),w+u*z)
    g=np.array([[k0,-1/k1],[k1,0]] if soft or not R.h(k0) else [[k0,0],[k1,1/k0]],dtype=object)
    a,c=(bi@g).T;cu=c*s if soft else c
    keep=[k for k in range(7) if k not in (j,i)]
    L=np.column_stack((a,cu-v*t,*[x for k in keep for x in fram(k,z).T]))
    assert not np.any(L@JL@L.T)
    residual,K=R.coordinate(L,JL);lift=np.column_stack((JL@L.T,K))
    def row(k,idx):
        cub=0;v0=np.zeros(12,dtype=object)
        if k not in (j,i):v0[2+2*keep.index(k)+idx]=1
        elif k==j:
            cub=int(idx==0);v0[idx]=1
        else:
            x,y=g[idx];cub=-x;v0[1]=y*(s if soft and idx==0 else 1)
        return np.concatenate(([cub],v0@lift))
    return L,residual,row,-(v@O@c)**2/m,other,s,soft
def graph_forms(i,j,other,s,soft,row):
    D='D';P='P';A,B=other
    label={0:row(0,0),1:row(1,0),2:row(2,1),'j':row(j,0),'k':row(j,1),D:row(6,1),P:row(6,0)}
    for k in other:label[k]=row(k,1);label[-k]=row(k,0)
    # Kernel rows are always ordered hard, remaining highs, marked high, low.
    # Exterior reduction on the three hard probes avoids 7x7 determinants.
    hc=np.array([label[k] for k in (0,1,2)],dtype=object)
    red,p=R.reduce(hc,5);assert len(p)==3
    fac=R.det(hc[:,p]);keep=[k for k in range(9) if k not in p]
    fac*=(-1)**sum(h-n for n,h in enumerate(p))
    vec={k:(r-r[p]@red)[keep] for k,r in label.items()}
    @cache
    def minor(labels):
        if len(set(labels))<len(labels):return (R.const(0),)*6
        a=np.array([vec[k] for k in labels],dtype=object)
        return tuple(fac*R.det(a[:,[0,1,2+l,2+r]]) for l,r in AB)
    roles={(r,e,f):[R.const(0) for _ in AB] for r in ('F','D','S') for e in range(3) for f in range(3-e)}
    def record(role,last):
        for za,zb,tail in product((0,1),(0,1),last):
            e,f=za+tail[1],zb+tail[2]
            seq=(D if za else A,D if zb else B,*tail[0])
            if len(set(seq))<4:continue
            coeff=tail[3]
            if soft and (za if A==i else zb):coeff*=s
            x=minor(seq);key=(role,e,f)
            for n,a in enumerate(x):roles[key][n]+=a*coeff
    spec=[(P,0,0,1),(-A,1,0,-1),(-B,0,1,-1)]
    record('F',[(('j',p),e,f,c) for p,e,f,c in spec])
    record('D',[(('j',D),0,0,1)])
    record('S',[((D,p),e,f,c) for p,e,f,c in spec]+[(('j','k'),0,0,1)])
    return {k:v for k,v in roles.items() if any(v)}
def assemble(L,res,roles):
    li,dl=R.array(L);rr,dr=R.array(res);items=list(roles)
    xx,dx=R.array(np.array([roles[k] for k in items],dtype=object))
    vec=[R.cvectors(li,rr,ab,V) for ab in AB]
    cv=R.A(np.stack([u.v[n] for u in vec]) for n in range(2*R.D+2))
    out=xx@cv
    return {k:out[i] for i,k in enumerate(items)},dx*(dl**6)*(dr**2)
def combine(forms,den,which):
    ans=[];Z=R.const(0)
    for idx in which:
        tab=V.J.tables()[2][idx][1]
        pcs=[V.C.pm(a) for k,a in tab];assert all(k=='C' for k,_ in tab)
        fs=[{(x,y):u[pm] for (k,x,y),u in forms.items() if k=='F'} for pm in pcs]
        ds=[forms.get(('D',0,0))[p] if ('D',0,0) in forms else None for p in pcs]
        ss=[{(x,y):u[p] for (k,x,y),u in forms.items() if k=='S'} for p in pcs]
        val=Z
        if ds[0] is not None:
            for a,b in permutations(range(4),2):
                c,d=[x for x in range(4) if x not in (a,b)]
                sums={}
                for (x,y),v in fs[c].items():
                    for (p,q),w in fs[d].items():
                        e=x+p;f=y+q
                        if e>2 or f>2:continue
                        z=v*w;sums[e,f]=z if (e,f) not in sums else sums[e,f]+z
                for (x,y),vv in ss[b].items():
                    Y=None
                    for (e,f),ww in sums.items():
                        if x+e>2 or y+f>2:continue
                        n=int(840*weight(3+x+y+e+f))
                        u=ww*n;Y=u if Y is None else Y+u
                    if Y is not None:val+=(ds[a]*vv*Y).sum()
        # Raw six-wave contact has a minus; combine the minus-three high
        # trace and minus-seven-thirds raised Fock coefficient separately.
        ans.append(-val/(den**4*840))
    return ans
def run(j,i,theta,xi,low,dirs,rs,which=(70,74)):
    L,res,row,pref,other,s,soft=geometry(j,i,theta,xi,low,dirs,rs)
    roles=graph_forms(i,j,other,s,soft,row);forms,d=assemble(L,res,roles)
    return [v*pref for v in combine(forms,d,which)]
if __name__=='__main__':
    now=process_time();z=run(3,0,1,[2,-1,3],1,[2,3,-1,4],[(2,-3),(3,1),(-1,2),(1,3)])
    print(json.dumps(dict(values=[[str(a) for a in v.v] for v in z],cpu=round(process_time()-now,2))))
