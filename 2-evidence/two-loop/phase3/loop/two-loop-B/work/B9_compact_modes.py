"""Radial exponential modes of the projected compact string sextic, uniformly in the frame phase."""
from B9_compact_pencil import *
from flint import fmpq_mat,fmpq_poly
from verify_six_wave_lift import exact_kernel

def minors_det(M):
    # Fraction-free determinant in Q[z]; row pivoting is necessary for the sparse projections.
    n=len(M);m=[list(r) for r in M];prev=pol([1]);sg=1
    for i in range(n-1):
        pivot=next((j for j in range(i,n) if m[j][i]),None)
        if pivot is None:return pol([])
        if pivot!=i:m[pivot],m[i]=m[i],m[pivot];sg=-sg
        u=m[i][i]
        for j in range(i+1,n):
            v=m[j][i]
            for k in range(i+1,n):
                numer=u*m[j][k]-v*m[i][k]
                q,rem=divmod(numer,prev);assert not rem
                m[j][k]=q
        prev=u
    return m[-1][-1]*sg

def complete(X,g,d,a):
    keys,A=array(X,g,d,a,0)
    # Clearing only the nonradial columns suffices away from z=0.
    allkeys=sorted(set(keys).union(*(set(c['radius']) for c in X)))
    A=dict(zip(keys,A));R=pol([])
    M=[A.get(k,[R]*4)+[pol([d*c['radius'].get(k,0)]) for c in X] for k in allkeys]
    piv=exact_piv([[Q(str(v(2))) for v in row] for row in M]);assert len(piv)==8
    cert=[]
    def minor(ids):
        val=minors_det([M[i] for i in ids]);assert val
        cert.append(dict(rows=[allkeys[i] for i in ids],det=list(map(str,val.coeffs()))))
        return val
    h=minor(piv);bad=[]
    for f,e in h.factor()[1]:
        if f==Z:continue
        ix=piv_mod_n(M,f)
        if len(ix)==8:h=h.gcd(minor(ix))
        else:bad.append((f,len(ix)))
    for f,r in bad:
        assert r==7,(str(f),r)
        # The second block of the denominator-cleared matrix pairs with z times y'.
        _,B=piv_mod_n(M,f,True);free=next(i for i in range(8) if i not in B)
        u=[pol([int(i==free)]) for i in range(8)]
        for j in sorted(B,reverse=True):
            u[j]=(-sum((q*x for q,x in zip(B[j],u)),pol([])))%f
        assert all(not sum((q*x for q,x in zip(row,u)),pol([]))%f for row in M)
        i=next(i for i in range(4) if u[i]);one,iv,_=(Z*u[i]).xgcd(f);assert one==1
        power=(u[i+4]*iv)%f
        compatible=all(not (u[4+j]-Z*power*u[j])%f for j in range(4))
        cert.append(dict(phase=list(map(str,f.coeffs())),rank=r,
                         power=list(map(str,power.coeffs())) if compatible else None,
                         joint_kernel=[list(map(str,v.coeffs())) for v in u]))
    return cert

def piv_mod_n(M,f,with_rows=False):
    base={};ids=[]
    for i,raw in enumerate(M):
        row=[p%f for p in raw]
        for j in sorted(base):
            if row[j]:
                c=row[j];row=[(p-c*b)%f for p,b in zip(row,base[j])]
        j=next((j for j,c in enumerate(row) if c),None)
        if j is not None:
            one,iv,_=row[j].xgcd(f);assert one==1
            base[j]=[(p*iv)%f for p in row];ids.append(i)
            if len(base)==len(row):break
    return (ids,base) if with_rows else ids

def main():
    cases=[];powers={2:set(),3:set()}
    for sign,X in basics().items():
        for g in (2,3):
            for d in (1,-1):
                for a in (1,-1):
                    cert=complete(X,g,d,a)
                    found=[r for r in cert if 'phase' in r]
                    print(sign,g,d,a,[(u['phase'],u['power']) for u in found],flush=True)
                    cases.append(dict(sign=sign,genus=g,orientation=d,angle=a,cert=cert))
                    for u in found:
                        if u['power'] is not None:
                            assert len(u['power'])==1 and '/' not in u['power'][0],u
                            powers[g].add(int(u['power'][0]))
    roots=powers[2]|{u-2 for u in powers[2]}|powers[3]|{-2,-4,-6}
    assert 0 not in roots
    pp=pol([1])
    for v in sorted(roots):pp*=1-Z/v
    assert pp(0)==1
    path=W/'B9-compact-modes.json'
    path.write_text(json.dumps(dict(cases=cases,powers={g:sorted(v) for g,v in powers.items()},
        filter_roots=sorted(roots),filter_coeffs=list(map(str,pp.coeffs())),
        inputs={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in
                (Path(__file__),W/'B9_compact_pencil.py',W/'B9_compact_gradient.py',W/'B9-compact-six.json')}),
        separators=(',',':'))+'\n',encoding='utf-8')
    print(sorted(roots),hashlib.sha256(path.read_bytes()).hexdigest(),flush=True)

if __name__=='__main__':main()
