"""Independent verifier for saved modular cuts. Reconstruct angular
coefficients with a Vandermonde solve, then find a nonzero minor of the
homogeneous transport. Reduce rational wall calibrations only for rank
tests. A zero minor supplies no characteristic-zero upper bound."""
from pathlib import Path
from fractions import Fraction as Q
from itertools import combinations
import numpy as np,json,sys
from A0006_benchmark import controls
W=Path(__file__).parent;P=65537
def red(x):
    q=Q(x);return q.numerator*pow(q.denominator,-1,P)%P
def piv(a):
    a=[list(map(lambda x:int(x)%P,r)) for r in a];cols=[];det=1
    if not a:return [],1
    for k in range(len(a[0])):
        n=len(cols)
        if n==len(a):break
        i=next((i for i in range(n,len(a)) if a[i][k]),None)
        if i is None:continue
        if i!=n:a[i],a[n]=a[n],a[i];det=-det
        s=a[n][k];det=det*s%P;v=pow(s,-1,P);a[n]=[x*v%P for x in a[n]]
        for j in range(len(a)):
            if j!=n:a[j]=[(x-a[j][k]*y)%P for x,y in zip(a[j],a[n])]
        cols.append(k)
    return cols,det%P
def vandermonde(x,y,pow_):
    # Solve transposed monomial system for the coefficient functional.
    z=[[Q(a)**i for a in x]+[Q(int(i==pow_))] for i in range(len(x))]
    for j in range(len(z)):
        i=next(k for k in range(j,len(z)) if z[k][j]);z[i],z[j]=z[j],z[i]
        q=z[j][j];z[j]=[w/q for w in z[j]]
        for k in range(len(z)):
            if k!=j:
                d=z[k][j];z[k]=[a-d*b for a,b in zip(z[k],z[j])]
    return sum(red(r[-1])*np.array(v,dtype=np.int64) for r,v in zip(z,y))%P
def reconstruct(z):
    out=[]
    for j in (3,4,5,6):
        k=4 if j==3 else j-3;r=k%2;xs=[];ys=[]
        for th in ([1,2,3,4,5,6,7,9] if r else [0,1,2,3,4,5,6,7,9]):
            vals=[z['values'].get(f'{j}-{th}-{i}') for i in range(7) if i!=j]
            if not all(v is not None for v in vals):continue
            assert len({tuple(v['direction']) for v in vals})==1
            xs.append(th**2);ys.append(sum(np.array(v['values'],dtype=np.int64) for v in vals)*pow(th if r else 1,-1,P)%P)
            if len(xs)==3-r:break
        assert len(xs)==3-r
        v=vandermonde(xs,ys,(k-r)//2)
        assert v.tolist()==z['summary'][str(j)],j
        out.append(v.sum(axis=0)%P)
    return sum(out)%P
def read(p):return json.loads(p.read_bytes())
def main():
    controls();rows=[];gx=[];wals=read(W/'A0010-wallshift.json')
    checks=[]
    for p in sorted(W.glob('A0010-contourcheck*.json')):
        if p.stat().st_size:
            v=read(p)
            observed=np.array(v['observed']);base=np.array(v['expected_mod'])
            nz=np.flatnonzero(base);assert len(nz)
            sigma=int(observed[nz[0]])*pow(int(base[nz[0]]),-1,P)%P
            assert np.array_equal(observed,base*sigma%P)
            checks.append((v['flag'],sigma))
    if checks:assert len(set(c for n,c in checks))==1
    flags=[];gs=[]
    for i in range(4):
        p=W/f'A0010-3210-all-lower-flag{i}.json'
        if not p.exists():continue
        z=read(p)
        if len(z['summary'])!=4:continue
        row=reconstruct(z);rows.append(row[1:].tolist());flags.append(i)
        s=W/f'A0010-3210-GX-exchange-{i}.json'
        if s.exists() and len(read(s)['summary'])==4 and checks:
            ex=int(reconstruct(read(s)));wall=red(wals[i]['total'])
            gs.append(dict(flag=i,polynomial=int(row[0]),ordered_exchange=ex,unscaled_wall=wall,
                        calibrated_wall=checks[0][1]*wall%P,initialized=int(row[0]+ex+checks[0][1]*wall)%P))
    r=len(piv(rows)[0]);minor=None
    for idx in combinations(range(len(rows)),r):
        if not r:break
        a=[rows[i] for i in idx];cols,_=piv(a)
        if len(cols)==r:
            _,d=piv([[v[i] for i in cols] for v in a]);minor=dict(flags=[flags[i] for i in idx],columns=cols,value=d);break
    assert minor or not r
    global_bound=max(2,r)
    if r and all(row[1]==0 for row in rows):
        known=read(W/'A0010-global-minor.json');assert known['triangular_matrix'][0][0]==(-1512)%P
        global_bound=max(global_bound,r+1)
    return dict(prime=P,completed_flags=flags,homogeneous_columns=rows,rank_lower_bound_over_Q=r,determining_minor=minor,
                combined_global_rigid_rank_lower_bound=global_bound,wall_calibration_checks=checks,reference=gs)
if __name__=='__main__':print(json.dumps(main(),indent=2))

