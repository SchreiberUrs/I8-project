"""Alternative crossed-character, flag-normal, Hodge and raw-table checks."""
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from hashlib import sha256
from itertools import combinations,product
from math import factorial,prod
from pathlib import Path
from random import Random
from subprocess import run
from time import perf_counter
import json,os
import physical_gravitino_cut
from flint import fmpq_mat
from A0013_angular_transfer import controls
from A0020_fourdim import parts,zc
ROOT=Path(__file__).resolve().parent
def trim(a):return tuple(x for x in a if x)
@cache
def kostka(lam,remaining,m):
    if not remaining:return int(not lam)
    if len(lam)>remaining:return 0
    if not m:return int(not lam)
    ds=[a-b for a,b in zip(lam,lam[1:]+(0,))]
    def rec(i,left,sh):
        if i==len(ds):
            return 0 if left else kostka(trim(sh),remaining-1,m)
        return sum(rec(i+1,left-j,sh+(lam[i]-j,)) for j in range(min(ds[i],left)+1))
    return rec(0,m,())
@cache
def ribbon(lam,d):
    """Independent row-by-row Young-diagram ribbon removal, with leg signs."""
    result=[]
    for top in range(len(lam)):
        remain=d
        for bottom in range(top,len(lam)):
            if bottom>top:
                remain-=lam[bottom-1]-lam[bottom]+1
            if remain<=0:break
            nextpart=lam[bottom+1] if bottom+1<len(lam) else 0
            if lam[bottom]-remain<nextpart:continue
            sh=lam[:top]+tuple(x-1 for x in lam[top+1:bottom+1])+(lam[bottom]-remain,)+lam[bottom+1:]
            result.append((trim(sh),(-1)**(bottom-top)))
    return tuple(result)
@cache
def char(lam,cyc):
    if not cyc:return int(not lam)
    return sum(s*char(sh,cyc[1:]) for sh,s in ribbon(lam,cyc[0]))
@cache
def frobenius(c,m):
    z=list(parts(m));f=factorial(m);u=Counter()
    for a in product(z,repeat=len(c)):
        d=tuple(sorted((n*x for n,part in zip(c,a) for x in part),reverse=True))
        u[d]+=prod(f//zc(t) for t in a)
    return u,f**len(c)
def crossed(n,m,sh,c):
    w,den=frobenius(c,m);total=sum(c0*char(sh,v) for v,c0 in w.items());assert not total%den
    return total//den
def chars():
    ds=json.loads((ROOT/'A0020-gale-characters.json').read_bytes())['shapes']
    nd,nc=0,0;parities=set();sig=sha256()
    for n,m,sh,t in ds:
        controls();sh=trim(sh)
        assert kostka(sh,n,m)==t['1'*n];nd+=1
        for c in parts(n):
            if len(c)>3:continue
            x=crossed(n,m,sh,c);assert x==t.get(''.join(map(str,c)),0),(n,m,sh,c,x)
            parities.add(bool(x<0));sig.update(f'{n}/{m}/{sh}/{c}/{x}\n'.encode());nc+=1
    assert len(parities)==2
    return dict(horizontal_strip_dimensions=nd,one_two_three_cycle_plethysms=nc,sha256=sig.hexdigest())
def mat(rows):return fmpq_mat([[str(x) for x in row] for row in rows])
def null(a):
    r,k=a.rref();pairs=[next(j for j in range(a.ncols()) if r[i,j]) for i in range(k)]
    return [[Q(int(i==j)) if i not in pairs else -Q(str(r[pairs.index(i),j])) for i in range(a.ncols())] for j in range(a.ncols()) if j not in pairs]
def coeff(row,b):return [sum(x*y for x,y in zip(row,col)) for col in b]
def fixture(n):
    rng=Random(97+n)
    ll=[[1+j*j for j in range(1,n+1)],[j for j in range(1,n+1)]]
    nn=null(mat(ll));tt=[[sum(d[j]*v for d,v in zip(nn,c)) for j in range(n)] for c in [[rng.randint(-8,8) for _ in nn] for a in range(2)]]
    a=[[ll[i][k]*tt[j][k] for k in range(n)] for i,j in product(range(2),repeat=2)]
    assert not any(map(sum,a));g=[v[:-1] for v in a];q=mat(g);rank=q.rank()
    assert rank==4 and len(null(q))==n-5
    gale=None
    if n==6:
        v=[(-1)**j*Q(str(mat([r[:j]+r[j+1:] for r in g]).det())) for j in range(5)]
        assert all(v) and all(sum(a*b for a,b in zip(row,v))==0 for row in g);gale=list(map(str,v))
    return dict(n=n,rank=rank,kernel=n-5,**({'signed_Gale_vector':gale} if gale else {}))
def special():
    n=9;l=[1+i for i in range(8)];rng=Random(922)
    tt=[]
    for a in range(2):
        vals=[rng.randint(-5,5) for _ in range(7)];tt.append(vals+[Q(-sum(x*y for x,y in zip(vals,l)),l[-1])])
    orig=[[a*b for a,b in zip(l,t)] for t in tt]
    assert mat(orig).rank()==2 and not any(map(sum,orig));k=null(mat(orig))
    deriv=[]
    for i in range(8):
        d=[int(i==j) for j in range(8)]
        deriv.append([z for t in tt for z in coeff([a*b for a,b in zip(t,d)],k)])
    assert mat(deriv).rank()==7 and all(sum(l[i]*deriv[i][j] for i in range(8))==0 for j in range(len(deriv[0])))
    # At ell=e_j in the next flag the two-row matrix vanishes. The free
    # seven deformations of the line have two entries apiece on distinct columns.
    tt=[[i+1 for i in range(7)],[(-1)**i*(2*i+1) for i in range(7)]]
    d2=[[t[k]*int(k==i) for t in tt for k in range(7)] for i in range(7)]
    assert mat(d2).rank()==7
    return dict(original_special_leg_rank=2,transverse_normal_ranks=[7,7],residual_first_fibre=len(k))
def hodge():
    ys=tuple(map(Q,(2,3,5,7)));zz=ys+tuple(1/a for a in ys);J=tuple(range(4,8))+tuple(range(4))
    sign=lambda qs:(-1)**sum(a>b for i,a in enumerate(qs) for b in qs[i+1:])
    tr=0;fixed=0
    for s in combinations(range(8),4):
        v=tuple(J[i] for i in s);c=tuple(i for i in range(8) if i not in v)
        if c!=s:continue
        tr+=sign(v+c)*prod(zz[i] for i in c);fixed+=1
    targ=prod(x-1/x for x in ys);assert abs(tr)==abs(targ) and fixed==16
    # In End(F), X_ij -> -X_(Jj,Ji) times the diagonal weight. Removing its scalar adds one.
    adj=1-sum(zz[i]/zz[j] for i,j in product(range(8),repeat=2) if i==J[j] and j==J[i])
    f=1-sum(x*x+1/(x*x) for x in ys);assert adj==f
    return dict(half_form_fixed_sets=fixed,Lambda4_twined=str(tr),spin_character=str(targ),adjoint_twined=str(adj))
def raw():
    csc=Path(os.environ['SystemRoot'])/'Microsoft.NET/Framework64/v4.0.30319/csc.exe'
    child=dict(os.environ,TEMP=str(ROOT),TMP=str(ROOT));target=ROOT/'A0020Crossing.exe'
    run([str(csc),'/nologo','/optimize+','/out:'+str(target),'A0020Crossing.cs'],cwd=ROOT,env=child,check=True,capture_output=True)
    got=run([str(target)],cwd=ROOT.parent,env=child,check=True,capture_output=True,text=True)
    lines=got.stdout.splitlines();assert lines==(ROOT/'A0020-crossing-table.txt').read_text().splitlines()
    return dict(default_table_lines=len(lines),canonical_LF_sha256=sha256(('\n'.join(lines)+'\n').encode()).hexdigest())
def main():
    st=perf_counter();controls()
    rows=[fixture(n) for n in range(6,10)]
    print(json.dumps(dict(generic_flags=rows,special_flags=special(),explicit_involutions=hodge(),characters=chars(),
        complete_crossing_table=raw(),seconds=perf_counter()-st),indent=2))
if __name__=='__main__':main()
