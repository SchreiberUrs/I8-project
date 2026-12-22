"""Upper bound on first absolute arities with orientation signs retained on nested internal subspaces."""
from simplex_reordered_allocation import *
from functools import cache
from collections import Counter
@cache
def max_parity(L,z,D,U,I,t,J,K):
    # J is the surviving fibre at rank three, K at rank four. The extra K-J directions need a vanishing label.
    t-=((I+t)%2)
    assert 0<=J<=K<=I and (L+z)%2==0 and (I+t)%2==0
    A=(L+abs(z))//2;B=L-A
    D=min(D,min(A,U)+min(B,U));lo=max(0,D-B,D-U);hi=min(D,A,U)
    assert lo<=hi
    # In each of three complementary internal subspaces choose its positive multiplicity.
    # Give two visible subspaces their linear coefficients and the excluded part coefficient zero.
    caphi=(I+t)//2;caplo=I-caphi;ans=0
    for p in {lo,hi}:
        q=D-p
        terms=sorted(((A-B,J),(p-q,K-J),(0,I-K)),reverse=True)
        base=B*J+q*(K-J)
        for total in {caplo,caphi,max(caplo,min(caphi,sum(size for gain,size in terms if gain>0)))}:
            take=total;score=base
            for gain,size in terms:
                n=min(size,take);score+=gain*n;take-=n
            assert take==0
            ans=max(ans,score)
    return ans

def resolved(L,z,D,U,J,Jtrace,K,Ktrace):
    A=(L+abs(z))//2;B=L-A;D=min(D,min(A,U)+min(B,U));lo=max(0,D-B,D-U);hi=min(D,A,U)
    assert lo<=hi and (J+Jtrace)%2==0 and (K+Ktrace)%2==0
    return max((L*J+sg*z*Jtrace+D*(K-J)+sg*(2*k-D)*(Ktrace-Jtrace))//2 for sg in (-1,1) for k in (lo,hi))

def setup(mode):
    from A0022_angle_schedule import data
    R,original=data();H=price('high-weight');grades=[tuple(v) for v in H['spherical_types']]
    sph={tuple(mu):row for mu,row in H['spinor_shapes']}
    Ltr={(n,tuple(mu)):abs(z) for n,mu,L,z,*_ in load(TRACK/'A0020-label-parity.json')['rows']}
    Itr={(tuple(mu),tuple(nu)):t for mu,nu,a,b,t,I in load(TRACK/'A0020-parity.json')['trace_bounds']}
    rows=load(TRACK/'A0021-lowrank.json')['rows']
    source={(n,m,tuple(mu)):(D,pk,bl) for n,m,mu,D,pk,bl in price('support')['even_label_kernel']}
    syz={(n,m,tuple(mu)):(diag,r) for n,m,mu,L,I,S,diag,neg,r,D,orr,ker,val in price('rank-three-syzygies')['rows']}
    intrinsic=price('three-parity')['rows'];tw={}
    if mode in ('en','full','jet','jet-twined','angular','final','reflected'):
        for v in load(ROOT/'en-kernel-twining.json')['sectors']:tw[v['arity'],tuple(v['shape'])]=v['parity_cap']
    signed={}
    if mode in ("full","jet","jet-twined","angular","final","reflected"):
        signed={tuple(mu):v for mu,v,_,__,___,____ in load(ROOT/"spin7-fibre-twining.json")["rows"]}
    from positive_jet_capacity import make as jet_budget
    positive=jet_budget(mode) if mode in ("jet","jet-twined","angular","final","reflected") else None
    def absbound(n,stage):
        gg=lambda a,b,q:all(r<q or w>a or w+t>a+b for r,w,t in stage)
        r=R[str(n)];old=original(stage,True)[1][n];cls=intrinsic[str(n)]['spherical_and_twined']
        bodies=pure=0
        for nn,m,sh,L,I,S,orig,sing in rows:
            if nn!=n:continue
            mu=tuple(sh);D,pk,blind=source[n,m,mu]
            def grade(q):
                if not any(r>=q for r,w,t in stage):return I
                return min(I,sum(v for (a,b),v in zip(grades,sph[mu]) if gg(a,b,q)))
            J,K=grade(3),grade(4)
            b=min(orig,L*K,D*K+(L-D)*J,blind+L*(J-S));pure_old=pk
            if m==6 and mu==tuple(8-x for x in reversed(mu)):
                z=Ltr[n,mu];t=Itr[mu,()]
                U=tw.get((n,mu),D)
                b=min(b,max_parity(L,z,D,U,I,t,J,K))
                pure_old=min(pure_old,max_parity(L,z,D,U,I,t,0,I))
                if mu in signed:
                    def gradetr(q):
                        return sum(signed[mu]) if not any(r>=q for r,w,t in stage) else sum(v for (a,b),v in zip(grades,signed[mu]) if gg(a,b,q))
                    a,c=gradetr(3),gradetr(4)
                    b=min(b,resolved(L,z,D,U,J,a,K,c))
                    pure_old=min(pure_old,resolved(L,z,D,U,0,0,I,sum(signed[mu])))
            bodies+=b;pure+=pure_old
        pj=positive(n,stage) if positive else r['positive_jets'];intr=sum(v for a,b,d,tr,v in cls if not a%2 and gg(a,b,3))
        return min(old,bodies+pj,pure+pj+intr)
    from projected_jet_capacity import make as projected_budget
    projected=projected_budget(mode) if mode in ("angular","final","reflected") else None
    @cache
    def ceil(stages,details=True):
        old,aa,gg=original(stages,True)
        if projected:gg={n:min(gg.get(n,0),projected(n,stages)) for n in range(4,10)}
        return old,{n:absbound(n,stages) for n in range(4,10)},gg
    return R,ceil
def calc(mode,save):
    import arity_filtered_allocation as sched
    import contextlib,io
    dat=setup(mode);old=sched.data;sched.data=lambda:dat
    try:
        with contextlib.redirect_stdout(io.StringIO()):z=sched.calc(False)
    finally:sched.data=old
    for nm in ('positive_jet_capacity.py','projected_jet_capacity.py','arity_filtered_allocation.py'):pins[nm]=sha256((ROOT/nm).read_bytes()).hexdigest()
    z['mode']=mode;z['previous_arity_price']=load(ROOT/'arity-filtered-allocation.json')['lower']
    z['input_sha256'].update(pins);z['input_sha256'][Path(__file__).name]=sha256(Path(__file__).read_bytes()).hexdigest()
    if save:(ROOT/('parity-kernel-allocation-'+mode+'.json')).write_text(json.dumps(z,indent=2)+'\n',encoding='ascii')
    print(mode,z['starting_capacity'],z['lower'],z['total'],[(c['rows'],round(c['tariff']/1e9,5)) for c in z['cells'] if c['rows']>50000],flush=True)
    return z
if __name__=='__main__':calc(sys.argv[1],'--save' in sys.argv)
