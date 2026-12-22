"""Exact linearized Einstein--three-form response to one charged form on eight null form waves.
Use exterior Fourier symbols (no i), G_ab=T_ab/2 and one fixed sign for the CS equation.
"""
from A0012_spin_response import *
from A0012_physical_kernels import weightsign,FULL
from collections import Counter
from math import prod
dual=G['dual']
@cache
def dualmask(m):
    v=[dual(i) for i in range(11) if m>>i&1];return sum(1<<i for i in v),(-1)**sum(a>b for i,a in enumerate(v) for b in v[i+1:])
@cache
def elements(m):return tuple((i,m^(1<<i),(-1)**((m% (1<<i)).bit_count())) for i in range(11) if m>>i&1)
def slots(F):
    d=[{} for i in range(11)]
    for m,c in F.items():
        for i,z,s in elements(m):d[i][z]=s*c
    return d
def lower(A):
    return {dm:s*c for m,c in A.items() for dm,s in [dualmask(m)]}
def inner(A,b):return sum(v*b.get(m,0) for m,v in A.items())
def trh(H):return sum(H.get((i,dual(i)),0) for i in range(11))
def stress(F,K):
    f,k=slots(F),slots(K);lk=list(map(lower,k));scalar=inner(F,lower(K));T={}
    for i in range(11):
        for j in range(i,11):
            s=inner(f[i],lk[j])+inner(f[j],lk[i])-int(i==dual(j))*scalar
            if s:T[i,j]=T[j,i]=s
    return T
def hact(H,F):
    z={};dirs=[[] for _ in range(11)]
    for (i,j),c in H.items():dirs[dual(j)].append((i,c))
    for m,c in F.items():
        for j,k,s in elements(m):
            for i,d in dirs[j]:
                if k>>i&1:continue
                acc(z,k|(1<<i),s*d*c*(-1)**((k%(1<<i)).bit_count()))
    return z
def hs_source(H,F,K):
    # First variation of the internal inverse metrics of the cross stress.
    f,k=slots(F),slots(K);lk=list(map(lower,k));hf=[hact(H,x) for x in f];T={}
    for i in range(11):
        for j in range(i,11):
            a=-inner(hf[i],lk[j])-inner(hf[j],lk[i])
            if a:T[i,j]=T[j,i]=a
    return T
def cs_source(F,K):
    z=lower(exterior(F,K));return {FULL^m:weightsign(FULL^m,m)*v for m,v in z.items()}
def divergence(p,F):
    z={}
    for m,c in F.items():
        for i,k,s in elements(m):
            if p[dual(i)]:acc(z,k,s*c*p[dual(i)])
    return z
def cmpadd(to,mul,x):
    for k,v in x.items():acc(to,k,mul*v)
def raised(p):return {1<<i:a for i,a in enumerate(p) if a}
def pack(d):return to_int(d) if d else ({},Q(0))
def full(row,ori,axis,cap=6,rad=1,return_data=False):
    H,V,P=chart(1,7,rad);f,ww=vp.load_public();h0,_,_=hdata()
    _,charged=states(H,ori,axis);A=8+ori;n=slot_n(h0[A],H[A],H[A])
    p0,(kind,C)=moved(charged[A],H[A],n,V[A],Q(1));assert p0==sparse(P[A]) and kind=='C'
    fs=[];neutral=[]
    for i in range(8):
        field=form(H[i],tuple(f[row][2][i])+(0,))[1][1];fs.append(pack(exterior(raised(P[i]),field)))
    for i,j in combinations(range(8),2):
        assert not stress(fs[i][0],fs[j][0]) and not cs_source(fs[i][0],fs[j][0])
    currents={0:(({},Q(0)),pack(C),pack(exterior(raised(P[A]),C)))};stats=[];st=perf_counter();bad=0;checks=0;ex={}
    for k in range(1,cap+1):
        nonzero=Counter();nupdates=Counter();maxnum=0
        for sub in combinations(range(8),k):
            m=sum(1<<i for i in sub);p=add(P[A],*(P[i] for i in sub));pp=selfdot(p);assert pp
            jc={};th={}
            for i in sub:
                (h,ch),_,(fx,cx)=currents[m^(1<<i)];fi,si=fs[i]
                if fx:
                    cmpadd(th,si*cx,stress(fi,fx));cmpadd(jc,si*cx,cs_source(fi,fx));nupdates['mixed form or CS']+=1
                if h:
                    flow={};cmpadd(flow,Q(trh(h),2),fi);cmpadd(flow,-1,hact(h,fi))
                    cmpadd(jc,si*ch,divergence(p,flow));nupdates['metric in Maxwell']+=1
            for i,j in combinations(sub,2):
                (h,ch),_,_=currents[m^(1<<i)^(1<<j)]
                if h:
                    fi,si=fs[i];fj,sj=fs[j]
                    cmpadd(th,ch*si*sj,hs_source(h,fi,fj));nupdates['metric in stress']+=1
            if divergence(p,jc):raise ArithmeticError(('Maxwell nonconservation',sub))
            cons={j:sum(p[dual(i)]*th.get((i,j),0) for i in range(11)) for j in range(11)}
            if any(cons.values()):raise ArithmeticError(('Einstein nonconservation',sub,cons))
            checks+=2
            trace=Q(trh(th),9)
            if trace:
                for i in range(11):acc(th,(i,dual(i)),-trace)
            grav={i:-v/pp for i,v in th.items()};c={i:-v/pp for i,v in jc.items()};flux=exterior(raised(p),c)
            currents[m]=pack(grav),pack(c),pack(flux)
            nonzero['H']+=bool(grav);nonzero['C']+=bool(c)
            if (grav or c) and k not in ex:
                x=grav if grav else c;key=min(x);ex[k]=[sub,str(key),str(x[key])]
        stats.append([k,dict(nonzero),dict(nupdates),perf_counter()-st])
    if return_data:return currents,fs,P
    return dict(stats=stats,examples=ex,conserved_currents=checks,seconds=perf_counter()-st)
def main():
    cap=int(sys.argv[1]) if len(sys.argv)>1 else 6;print(json.dumps(full(0,0,0,cap),indent=2))
if __name__=='__main__':main()

