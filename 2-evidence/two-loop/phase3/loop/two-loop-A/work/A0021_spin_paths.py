"""Two and three occupied paths on a physical 5H4psi worst-weight row, with independent exact checks."""
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import product,permutations,combinations
from math import prod,factorial,lcm
from pathlib import Path
from time import perf_counter
import json
from A0021_fixture import waves,sources,dot,eta
from A0021_pauli_volume import vol_hessians,universal,subs
from A0013_riesz_theta import scalar,cov,controls
from A0004_tensor import rising,radial
from flint import fmpz_mpoly_ctx,fmpq_mat
import numpy as np

def factors(word):
    return [(j,c) for j,s in enumerate(word) for c in s if c!='-']
def normal(word):
    # Use integer coefficients inside the covariance ring; restore the common
    # harmonic-number and u-coordinate denominators after collecting.
    slots=factors(word);t=len(slots);r=t+1;L=2**(2*sum(w=='u' for i,w in slots))*lcm(*range(1,r+1))
    H=[sum((Q(1,i) for i in range(1,j+1)),Q()) for j in range(r+1)]
    plain=cov[0][0]*0;mark=plain
    def terms(q):
        if q=='u':return [('n',Q(1,2)),('x',Q(1,2))]
        if q=='v':return [('n',1),('x',-1)]
        return [(q,1)]
    for typ in ([('nn',1),('xx',-3),('G',-2)] if any(w=='z' for i,w in slots) else [('nn',1)]):
        seq=[(2,'v'),(2,'v')];gr=None
        for j,w in slots:
            if w=='z':
                if typ[0]=='G':gr=j
                else:seq.extend((j,a) for a in typ[0])
            else:seq.extend([(j,w)]*2)
        for choices in product(*(terms(w) for j,w in seq)):
            ix=tuple(sorted(j for (j,w),(a,c) in zip(seq,choices) if a=='x'))
            if len(ix)%2:continue
            ax=tuple(sorted(j for (j,w),(a,c) in zip(seq,choices) if a=='n'));h=len(ix)//2
            coef=Q((-1)**h*typ[1])*prod(c for a,c in choices)
            s=scalar(ix);a=scalar(ax);z=s*a;extra=z*0
            if gr is not None:
                extra=s*cov[gr][gr]*a
                z=a*scalar(tuple(sorted(ix+(gr,gr))))+extra
            v=coef*L;w=v*H[h];assert v.denominator==w.denominator==1
            plain+=int(v)*z;mark+=int(w)*z+int(2*v)*extra
    assert not plain
    return mark,L,r
def bcheck(word):
    # Independent B10 transverse metric insertion in six Cartesian Gaussian variables.
    slots=factors(word);r=1+len(slots);S=fmpz_mpoly_ctx.get(('a','b','c','d','e','f'))
    y=S.gens();V=[(a,b,-a-b) for a,b in zip(y[::2],y[1::2])];n,x,t=V
    body=(n[2]-x[2])**2
    for i,w in slots:
        A={'u':(n[i]+x[i])**2,'v':(n[i]-x[i])**2,'z':n[i]**2-x[i]**2-2*t[i]**2}
        if w!='-':body*=A[w]
    den=4**sum(w=='u' for i,w in slots)
    body=S.from_dict({tuple(map(int,e)):(-1)**((e[2]+e[3])//2)*int(v) for e,v in body.terms() if not (e[2]+e[3])%2})
    A,B,C=1,2,3;U=A*B+A*C+B*C
    X=(A+C)*(x[0]**2+t[0]**2)+2*C*(x[0]*x[1]+t[0]*t[1])+(B+C)*(x[1]**2+t[1]**2)
    Y=U*(x[0]*t[1]-x[1]*t[0])**2
    root=Path(__file__).resolve().parents[2]/'two-loop-B/work/B10-normal-trace.json'
    rows=json.loads(root.read_bytes())['coefficients'][str(r)]
    L=lcm(*(Q(v).denominator for a,b,v in rows))
    P=sum((int(L*Q(v))*X**a*Y**b for a,b,v in rows),S.constant(0))
    @cache
    def mom(a,b):
        a,b=int(a),int(b)
        if (a+b)%2:return Q(0)
        return Q(int(scalar((0,)*a+(1,)*b)(A,B,C)),(2*U)**((a+b)//2))
    value=sum((int(v)*prod(mom(a,b) for a,b in zip(e[::2],e[1::2])) for e,v in (body*P).terms()),Q())/(L*den)
    pol,d,_=normal(word);direct=Q(int(pol(A,B,C)),d*(2*U)**r)
    assert direct==value,(word,direct,value)
    return str(value)
@cache
def kernel(word):
    pol,L,r=normal(word);a=tuple(1+int(t!='-') for t in word);j=11+r-sum(a);assert j==9
    res=Q()
    for e,v in pol.terms():
        rr=tuple(j+int(t) for t in e)
        res+=int(v)*prod(rising(x,y) for x,y in zip(a,rr))*radial(11+2*r+2*j,*(x+y for x,y in zip(a,rr)))
    return -res/(L*2**r*factorial(j))
def moment(P,ps,check):
    k=len(ps)
    if not k:return Q(dot(P,P)**9)
    ring=fmpz_mpoly_ctx.get(tuple('z'+str(i) for i in range(k)));xs=ring.gens()
    q=ring.constant(dot(P,P))+sum(2*dot(P,p)*x for p,x in zip(ps,xs))
    for i,j in combinations(range(k),2):q+=2*dot(ps[i],ps[j])*xs[i]*xs[j]
    L=2520**k
    v=Q(sum(int(c)*(L//prod(int(z)+1 for z in e)) for e,c in (q**9).terms()),L)
    if check:
        w=nc();total=0
        for inds in product(range(10),repeat=k):
            Qp=9*P+sum((i*p for i,p in zip(inds,ps)),start=P*0)
            total+=prod(w[i] for i in inds)*dot(Qp,Qp)**9
        assert v==Q(total,81**9*sum(w)**k)
    return v
@cache
def nc():
    A=fmpq_mat([[str(Q(i,9)**j) for i in range(10)] for j in range(10)])
    z=A.solve(fmpq_mat([[str(Q(1,j+1))] for j in range(10)]));v=[Q(str(z[i,0])) for i in range(10)]
    L=lcm(*(x.denominator for x in v));return tuple(int(x*L) for x in v)
def main():
    import sys
    rank=int(sys.argv[1]) if len(sys.argv)>1 else 4
    st=perf_counter();controls();fixture,ps,hs,sp=waves(rank=rank);basis=np.eye(11,dtype=np.int64);f=sources(sp,basis[4])
    H,Pi,J,frac=vol_hessians(hs,kernels=True);M=(J@eta).reshape(66,121)@(J@eta).transpose(0,2,1).reshape(66,121).T
    edge=[Pi,Pi@M@Pi];QH=[[z@a for z in H] for a in edge]
    @cache
    def end(s,t,i,j):
        num=sum(int(x)*int(y) for x,y in zip(QH[i][s].ravel(),QH[j][t].T.ravel()))
        return Q(num,(4*frac)**2*18**(2+i+j))
    checks={};rows=[];buckets=Counter();count=Counter();allrows=Counter();src={}
    for occ in (0,2,3):
        for active in ([()] if not occ else [(u,v) if occ==2 else (u,v,4) for u in (0,1) for v in (2,3)]):
            keep=31^sum(1<<i for i in active)
            for pos in permutations(range(3),occ):
                line=['-']*3
                for j,i in zip(pos,active):line[j]=('u','u','v','v','z')[i]
                word=''.join(line);k=kernel(word)
                if word not in checks:checks[word]=bcheck(word)
                if not occ:assert k==-universal()[0]
                for ferm,num in f.items():
                    a,b,c,d=ferm;sg=(-1)**sum(x>y for j,x in enumerate(ferm) for y in ferm[j+1:])
                    for S in subs(keep):
                        T=keep^S;block=end(S,T,int(0 in pos),int(1 in pos))
                        ident=(tuple(active),a,b,S)
                        if ident not in src:
                            P=ps[5+a]+ps[5+b]+sum((ps[i] for i in range(5) if S>>i&1),start=ps[0]*0)
                            src[ident]=moment(P,[ps[j] for j in active],bool(active) and a==0 and b==1 and S in (0,keep))
                        z=sg*num*block*src[ident]*k
                        group='bare' if not occ else 'both_H' if occ==2 and 2 not in pos else 'H_and_C' if occ==2 else 'all_three'
                        buckets[group]+=z;allrows[group]+=1;count[group]+=bool(z)
                        rows.append([group,active,pos,ferm,S,str(z)])
    import hashlib
    factored={}
    if 'factors' in sys.argv:
        scal=Counter()
        for group,active,pos,ferm,S,value in rows:
            assert f[tuple(ferm)]
            scal[group,tuple(ferm)]+=Q(value)/f[tuple(ferm)]
        factored['polarization_independent_coefficients']={group:{','.join(map(str,ferm)):str(scal[group,ferm]) for ferm in f} for group in buckets}
    assert all(buckets.values())
    print(json.dumps(dict(**factored,fixture=fixture,terms=allrows,nonzero=count,
        stripped_residues={k:str(v) for k,v in buckets.items()},normal_kernels={w:str(kernel(w)) for w in checks},
        independent_B10_cartesian_checks=checks,summed_momentum_integrals=len(src),
        canonical_assignments_sha256=hashlib.sha256(json.dumps(rows,separators=(',',':')).encode()).hexdigest(),
        seconds=perf_counter()-st,units='Pauli endpoints with determinant variations, de Donder propagators, unit trace inner product for the metric principal derivative term and unit three-form identity for the Maxwell principal derivative term. Each group has its own common action, vertex and symmetry prefactor.'),indent=2))
if __name__=='__main__':main()

