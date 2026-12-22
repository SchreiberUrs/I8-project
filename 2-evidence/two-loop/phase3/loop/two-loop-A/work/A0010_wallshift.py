"""Leading GX triple-residue contribution when one 3210 soft contour
is moved innermost. Eliminate its previously dominant variable on the
linear wall. The common-contour coefficient is then zero and the other
coefficient is a single inverse-linear-form expansion."""
from A0010_gxwall import *
from A0010_wallrow import TYPES
from A0010_rank_batch import FLAGS,XI
from functools import cache
from math import comb
from pathlib import Path
def qcoef(x,h):
    v=R.const(x).v[h]
    return F(int(v.numerator),int(v.denominator))
@cache
def rowdata():
    return json.loads(Path(__file__).with_name('A0010-wallrow.json').read_bytes())
def evalrow(name,a,b):
    den,d=rowdata()[name];vals=[a.get(w,0) for w in TYPES[0]]+[b.get(w,0) for w in TYPES[1]]
    res=0
    for k,c in d.items():
        k=int(k);z=1
        for x in vals:
            n=k%5;k//=5
            if n:z*=x**n
        res+=c*z
    return res/ F(den)
def leading(side,rs,sc,j,marked=None):
    if marked is None:marked=j
    l,r=pairframe(side,XI,rs,sc,j);ts=[]
    for b in (0,1):
        u={}
        for w in TYPES[b]:
            occ=[0,0,1]+[int(w>>i&1) for i in range(4)]
            ll=[occ[i] for i in l[0]];h=2-sum(ll)
            if h not in (0,1):continue
            rr=[1-h]+[occ[i] for i in r[0]]
            if sum(rr)!=2+b:continue
            # Identify eta_-P=-eta_P because the two internal lambdas are
            # equal here. This cancels the sign of moving the internal
            # generator to the front of the left-right flavour block.
            sg=(-1)**sum(i>g for i in l[0] if occ[i] for g in r[0] if occ[g])
            x=tuplepol(l,ll+[h],b)*tuplepol(r,rr,b)
            assert all(not qcoef(x,h) for h in range(b))
            u[w]=sg*qcoef(x,b)
        # Leading residual polynomial is killed by diagonal exterior Q.
        for ww in range(16):
            if ww.bit_count()==3+b:
                val=sum((-1)**(ww%(1<<i)).bit_count()*u.get(ww^(1<<i),0) for i in range(4) if ww>>i&1)
                assert not val,(side,j,b,ww,u,val)
        ts.append(u)
    complete=sum(evalrow(name,*ts) for name in rowdata())
    assert complete==0,('closed pole must have zero complete unsplit source trace',side,complete)
    m=pols(l);pis=prod(m[:3])+sum(x**3 for x in pols(r))/3
    coeff=qcoef(pis,3)
    # -1 is the archived triple incidence, -1/3 is the middle R5 coefficient.
    return [evalrow(n+str(marked),*ts)*coeff/3 for n in ('psi','grav')]
def interp(x,y,k):
    z=F(0)
    for i,a in enumerate(x):
        q=[F(1)];den=1
        for g,b in enumerate(x):
            if i==g:continue
            q=[p-b*s for p,s in zip([0]+q,q+[0])];den*=a-b
        z+=q[k]*y[i]/den
    return z
alpha=[3,0,1,2]
def calc(fi):
    right=FLAGS[fi];hard=[(1,0),(0,1),(-1,-1)]
    rec=[]
    for h in range(3):
        c=[br(r,hard[h]) for r in right]
        for pair in ((0,1),(2,3)):
            e,d=pair;others=[k for k in range(4) if k not in pair]
            side=(h,e+3,d+3);xs=[0,1,2,3];vals=[]
            for x in xs:
                sc=[1]*4;sc[others[0]]=x
                vals.append(leading(side,right,sc,d))
            wt=-F((-c[d])**alpha[d],c[e]**(alpha[d]+1))
            v=[wt*interp(xs,[q[i] for q in vals],alpha[others[0]]) for i in (0,1)]
            rec.append(dict(side=side,marked=d,correction=list(map(str,v))))
        side=tuple([g for g in range(3) if g!=h]+[3]);e,d=2,3
        w=leading(side,right,(1,0,1,1),d)
        wt=-F((-c[d])**2,c[e]**3)
        rec.append(dict(side=side,marked=d,correction=[str(wt*v) for v in w]))
    return dict(flag=fi,walls=rec,total=str(sum(F(q) for x in rec for q in x['correction'])))
if __name__=='__main__':controls();print(json.dumps([calc(i) for i in range(4)],indent=1))

