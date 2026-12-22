"""Mixed physical response on the exact neutral background in tensor/Clifford coordinates."""
from A0012_boson_response import *
from A0012_nine_plane import qmatrix
from A0012_physical_kernels import csr,csr_matrix,np,Bblade
from scipy.sparse import eye,kron
from itertools import combinations
from math import comb
from fractions import Fraction as Q
def sums(*terms):
    out={}
    for t,d in terms:
        if t:cmpadd(out,t,d)
    return out
@cache
def Kunit(r):
    ix=[];jx=[];v=[]
    for a in range(11):
        for b in range(11):
            if len({a,b,r})!=3:continue
            s=(-1)**((a>r)+(a>b)+(r>b))
            i,j,z=Bblade((1<<a)|(1<<b)|(1<<r))
            ix.extend((a*32+i).tolist());jx.extend((b*32+j).tolist());v.extend((s*z).tolist())
    return csr(ix,jx,v,(352,352)).tocsc()
@cache
def blade2(b,r):
    if b==r:return csr_matrix((352,352),dtype=np.int64)
    m=(1<<b)|(1<<r);x=np.zeros((32,32),dtype=np.int64)
    for j in range(32):
        for i,t in G['blade_basis'](m,j).items():x[i,j]=int(t)*(1 if b<r else -1)
    return kron(eye(11,dtype=np.int64),csr_matrix(x),format='csc')
def linear_mom(gen,p,v):
    vv,c=pack(v);return sums(*[(c*t,integer_mv(gen(i),vv)) for i,t in enumerate(p) if t])
def Km(p,v):return linear_mom(Kunit,p,v)
def rotor(b,p,v):return linear_mom(lambda r:blade2(b,r),p,v)
def VF(h,v,transpose=False):
    out={}
    for (a,b),t in h.items():
        i,j=(dual(b),a) if transpose else (a,dual(b))
        for m in range(32):
            x=v.get(32*j+m)
            if x:acc(out,32*i+m,t*x)
    return out
def hp(h,p):
    return tuple(sum(h.get((a,i),0)*p[dual(i)] for i in range(11)) for a in range(11))
def kprime(h,u,p,v):
    if not h:return {}
    kin=Km(p,v)
    z=sums((Q(trh(h),2),kin),(-Q(1,2),VF(h,kin,True)),(-Q(1,2),Km(p,VF(h,v))),(-Q(1,2),Km(hp(h,p),v)))
    for b in {j for i,j in h}:
        y=rotor(b,u,v)
        if y:
            w=tuple(h.get((a,b),0) for a in range(11))
            cmpadd(z,Q(1,4),Km(w,y))
    return z
@cache
def punit(m):return pmat({m:1}).tocsc()
def Pop(F,v):
    fi,cf=pack(F);vv,cv=pack(v)
    if not fi or not vv:return {}
    if max(abs(t) for t in fi.values())<2**48:return {k:cf*cv*t for k,t in integer_mv(pmat(fi),vv).items()}
    return sums(*[(cf*cv*x,integer_mv(punit(m),vv)) for m,x in fi.items()])
def pprime(H,F,v):
    if not H:return {}
    return sums((Q(trh(H),2),Pop(F,v)),(-Q(1,2),VF(H,Pop(F,v),True)),(-Q(1,2),Pop(F,VF(H,v))),(-Q(1,2),Pop(hact(H,F),v)))
def inv(p,J):
    cc,fac=pack(sparse(p));k=tuple(cc.get(i,0) for i in range(11));return mv(rawN(k),fac/(81*selfdot(p)),J)
def divspin(p,u):
    v={}
    for j,x in u.items():acc(v,j%32,p[j//32]*x)
    return v
def mul(c,v):return {k:c*x for k,x in v.items() if c*x}
def unpack(w):return mul(w[1],w[0])
def inputs_mixed(row,ori,axis,cap):
    currents,flux,P=full(row,ori,axis,cap,return_data=True);H,V,_=chart(1,7,1);h0,_,_=hdata();_,ch=states(H,ori,axis)
    B=9-ori;n=slot_n(h0[B],H[B],H[B]);pp,(sg,v)=moved(ch[B],H[B],n,V[B],Q(1));assert sg=='psi'
    return currents,list(map(unpack,flux)),P,{32*i+k:c for (i,k),c in v.items()}
def pilot(row=0,ori=0,axis=0):
    cur,fs,P,spin=inputs_mixed(row,ori,axis,1);a=8+ori;b=9-ori;pa,pb=P[a],P[b];fab=unpack(cur[0][2])
    J=Pop(fab,spin);qab=add(pa,pb);assert not divspin(qab,J)
    vAB=inv(qab,J);I=Km(qab,vAB)
    v=next(iter(J));kinfactor=Q(I.get(v,0),J[v]);assert I==mul(kinfactor,J) and kinfactor
    cols=[];nonempty=0
    for i,F in enumerate(fs):
        qa,qb=add(pa,P[i]),add(pb,P[i]);q=add(qa,pb);Jb=Pop(F,spin)
        assert not divspin(qb,Jb)
        vB=mul(-1/kinfactor,inv(qb,Jb));vAB1=mul(-1/kinfactor,vAB)
        h,_,f=cur[1<<i];h=unpack(h);f=unpack(f)
        col=[kprime(h,qa,pb,spin),sums((1,Pop(fab,vB)),(1,Pop(F,vAB1))),Pop(f,spin)]
        div=[divspin(q,x) for x in col]
        for k in range(32):
            r=[d.get(k,0) for d in div]
            if any(r):cols.append(r);nonempty+=1
    M=qmatrix(cols);R,rk=M.rref()
    return dict(inverse_symbol_check=str(kinfactor),rows=nonempty,rank=rk,
        rref=[[str(a) for a in r] for r in R.tolist()[:rk]])
def propagate(cap):
    st=perf_counter();cur,fs,P,spin=inputs_mixed(0,0,0,cap);A,B=8,9;pf=Q(-1,4)
    spin_branch={0:(P[B],spin)}
    for i,F in enumerate(fs):
        p=add(P[B],P[i]);J=Pop(F,spin);assert not divspin(p,J)
        spin_branch[1<<i]=(p,mul(-pf,inv(p,J)))
    for i,j in combinations(range(8),2):
        assert not Pop(fs[i],spin_branch[1<<j][1])
        assert not Pop(fs[j],spin_branch[1<<i][1])
    @cache
    def pm(m,seed):
        return add(P[seed],*(P[i] for i in range(8) if m>>i&1))
    out={};stats=[];samples={}
    for n in range(cap+1):
        before=perf_counter();nonzero=0;terms=Counter();largest=0
        for subs in combinations(range(8),n):
            m=sum(1<<i for i in subs);q=add(pm(m,A),P[B]);J={}
            for i in subs:
                v=out[m^(1<<i)]
                if v:cmpadd(J,pf,Pop(fs[i],v));terms['Pauli neutral']+=1
            for b,(p,s) in spin_branch.items():
                if b&m!=b or not s:continue
                u=m^b;h,_,f=cur[u]
                if f[0]:
                    cmpadd(J,pf*f[1],Pop(f[0],s));terms['Pauli charged']+=1
                if h[0]:
                    cmpadd(J,h[1],kprime(h[0],pm(u,A),p,s));terms['metric RS']+=1
                for i in subs:
                    if not u>>i&1:continue
                    hh=cur[u^(1<<i)][0]
                    if hh[0]:
                        cmpadd(J,pf*hh[1],pprime(hh[0],fs[i],s));terms['metric Pauli']+=1
            assert not divspin(q,J),('longitudinal residual',subs,divspin(q,J))
            wave=mul(-1,inv(q,J)) if J else {}
            assert Km(q,wave)==mul(-1,J),('Euler inverse',subs)
            out[m]=wave;nonzero+=bool(wave);largest=max(largest,len(wave))
            if wave and n not in samples:
                ix=min(wave);samples[n]=[subs,ix,str(wave[ix])]
        stats.append(dict(neutrals=n,subsets=comb(8,n),nonzero=nonzero,max_components=largest,updates=dict(terms),seconds=perf_counter()-before))
        if any((r/tag).exists() for r in (TRACK,TRACK.parent) for tag in ('STOP','PAUSE')):raise SystemExit('control file')
    return dict(stats=stats,examples=samples,seconds=perf_counter()-st,units='K=Gamma[a,p,b]; CJS Pauli=-D(F)/4 in this Clifford frame; CS=+star(FF) in the equation; Einstein G=T/2')
if __name__=='__main__':print(json.dumps(propagate(int(sys.argv[1])) if len(sys.argv)>1 else pilot(),indent=2))

