"""Common-chamber extreme quintic 4+5 walls for the raised k1 B0 ordinary row."""
from A0011_outer_toric import *
from A0011_wall_audit import signs
from A0011_quintic_covariant import five as physical_five,physical_coeff
from B6_gx_absolute import component
from types import FunctionType
import inspect
def signed(A,j):
    z=inspect.getsource(component)
    z=z.replace('actual=-prod(hs)*(d5+pi*r4)',"new=physical_five(LR,[[u@R for u in vv] for vv in us]);assert new[0]==0;actual=-prod(hs)*new[1]/pi")
    z=z.replace('T.m.f4(ta,la,1)*(T.m.f5(tb,lb,2)+pi*T.m.f5(tb,lb,1))','T.m.f4(ta,la,0)*physical_coeff(tb,lb)[1][0]')
    g=dict(component.__globals__,physical_five=physical_five,physical_coeff=physical_coeff)
    exec(compile(z,'quintic_extreme_sign','exec'),g)
    return FunctionType(signs.__code__,dict(signs.__globals__,component=g['component']))(A,j)
def expr_pure(A,j,alpha,rs):
    other=[k for k in range(3,7) if k!=j];a,b=sorted(set(A)-{j})
    powers={k:tuple(int(q>=i) for q in range(3)) for i,k in enumerate(other)};powers[j]=powers[a]
    xi={k:F.const(q) for k,q in enumerate(central.XI,3)};xi[3]+=F.Q(F.G[3]);rs=dict(zip(range(3,7),rs));ell={k:(v,F.const(1)) for k,v in xi.items()}
    def c(i,k):return br(ell[i],ell[k])*br(rs[k],rs[i])
    ratio=mon(sub(powers[a],powers[b]));slope=c(b,j)+ratio*c(a,j);Z=-c(a,b)/slope;assert F.h(Z)
    unit={k:Z if k==j else F.const(1) for k in rs};sc={k:mon(powers[k])*v for k,v in unit.items()}
    l=dict(ell);h=((1,0),(0,1),(-1,-1));ht={i:tuple(F.const(x)-sum(sc[k]*rs[k][q] for k in rs)/3 for q,x in enumerate(row)) for i,row in enumerate(h)}
    st={k:mon(sub(powers[k],T))*v for k,v in unit.items()};sl=[[F.const(0),F.const(0)] for h in range(3)]
    for q in (0,1):
        X,Y=[sum(st[k]*(int(q==0)-ell[k][q])*rs[k][m] for k in rs) for m in (0,1)]
        for row,C in zip(sl,((2*X-Y)/3,(2*Y-X)/3,-(X+Y)/3)):row[q]=C
    l.update({i:(1+mon(T)*p[0],mon(T)*p[1]) for i,p in enumerate(sl)})
    t7=tuple(xi[b]*rs[b][m]+ratio*(xi[a]*rs[a][m]+xi[j]*Z*rs[j][m]) for m in (0,1))
    ix=next(k for k in (0,1) if F.h(t7[k]))
    l[7]=(F.const(1),(rs[b][ix]+ratio*(rs[a][ix]+Z*rs[j][ix]))/t7[ix])
    ht.update(rs);ht[7]=t7
    @cache
    def lb(i,k):
        if i<3 and k<3:return Laurent(sl[k][1]-sl[i][1]+mon(T)*br(sl[i],sl[k]),T)
        return f(br(l[i],l[k]))
    @cache
    def db(i,k):
        if {i,k}=={7,b}:
            p=add(powers[a],powers[b]);v=xi[a]*br(rs[a],rs[b])+xi[j]*Z*br(rs[j],rs[b])
            return Laurent(v if i==7 else -v,p)
        vi=powers[b] if i==7 else powers.get(i,O);vk=powers[b] if k==7 else powers.get(k,O)
        return Laurent(unit.get(i,1)*unit.get(k,1)*br(ht[i],ht[k]),add(vi,vk))
    p4=(lb(j,7)/db(a,b))**4
    pi=prod(lb(i,k)*db(k,i) for i,k in combinations(A,2));tail=(7,)+tuple(k for k in range(7) if k not in A)
    terms=[]
    for i,k in combinations(tail,2):
        m,n,o=[h for h in tail if h not in (i,k)]
        terms.append(db(i,k)*lb(i,k)**5*(lb(m,n)*lb(n,o)*lb(o,m))**2)
    body5=terms[0]
    for v in terms[1:]:body5+=v
    ws=[db(0,1)*db(7,k) if k in A else None for k in range(3,7)]
    ps=[v*prod(w**d for w,d in zip(ws,p) if d) for p,v in words(0,j-2).items() if all(not d or w is not None for w,d in zip(ws,p))]
    if not ps:return None
    trace=ps[0]
    for v in ps[1:]:trace+=v
    return -p4*body5*trace/(pi*840*Laurent(slope,powers[b])*Laurent(Z,powers[j])**(alpha[j-3]+1))
def pure(A,j,alpha,vel):
    tar=cumul([alpha[k-3] for k in range(3,7) if k!=j]);F.ring=F.Box((0,0,0,0))
    a=expr_pure(A,j,alpha,rays())
    if a is None:return '0'
    cap=sub(tar,a.p)
    if min(cap)<0:return '0'
    F.ring=F.Box((*cap,vel));b=expr_pure(A,j,alpha,rays());assert a.p==b.p
    return str(F.pol(b.v)[(*cap,vel)])
def allwalls(j,h):
    alpha=(2+h,0,0,1);out=[]
    for A in walls(j):out.append([A,factor(A,j,alpha,h,seed='E')])
    for A in combinations(range(3,7),3):
        if j in A and min(A)<j:out.append([A,pure(A,j,alpha,h)])
    return out
if __name__=='__main__':
    j=int(sys.argv[1]);h=int(sys.argv[2]);print(json.dumps(allwalls(j,h)))

