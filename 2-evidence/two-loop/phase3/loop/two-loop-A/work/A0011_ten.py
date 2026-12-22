"""Determine homogeneous rank and saturation on the nine minimal reads plus raised k1 B0.
Rebuild all three angular projections by direct rational Lagrange interpolation."""
from A0010_verify_matrix import W,controls,read
from replay_A0010 import digest
from fractions import Fraction as Q
from math import prod
from itertools import combinations
from collections import defaultdict
from A0010_Qgeom import Exact
from flint import fmpq_mat,nmod_mat
from pathlib import Path
import json
P=65537
def red(v):
    v=Q(str(v));return v.numerator*pow(v.denominator,-1,P)%P
def lag(xs,ys,k):
    a=Q(0)
    for x,y in zip(xs,ys):
        other=[z for z in xs if z!=x]
        h=len(other)-k
        a+=Q(y*(-1)**h*sum(prod(S) for S in combinations(other,h)),prod(x-z for z in other))
    return red(a)
def main():
    controls();p=W/'A0011-nine.json';lo=W/'A0011-low-mhv.json';wall=W/'A0011-wall-audit.json'
    files=[p,lo,wall,Path(__file__),W/'A0011_higher_blocks.py'];mm=read(p)
    old=mm['exact_matrix'];fill=list(map(red,mm['candidate_fill']));tot=[*map(red,read(lo)['low_first_velocity_MHV']),*([0]*8)]
    marked=[tot.copy()]
    for j in (4,5,6):
        f=W/f'A0011-higher-3321-k1-B0-mark{j}.json';files.append(f);z=read(f);M=defaultdict(lambda:[0]*10)
        assert len(z['values'])==30
        for pair,r in z['values'].items():
            t,i=map(int,pair.split('/'));assert i!=j and len(r['inner'])==10
            M[t]=[x+y for x,y in zip(M[t],r['contact']+[sum(map(red,r['inner']))])]
        xs=sorted(M);assert len(xs)==5;k=1 if j in (4,5) else 2
        cc=[lag(xs,[M[t][c] for t in xs],k) for c in range(10)]
        for c in range(10):assert lag(xs,[M[t][c] for t in xs],4)==0
        assert cc==z['projected'];marked.append(cc)
        tot=[(x+y)%P for x,y in zip(tot,cc)]
    gw=red(read(wall)['total']);row=tot[:8]+[(tot[8]+tot[9]+gw)%P]
    O=fmpq_mat(old);assert O.rank()==4 and all(not v[0] for v in O.tolist())
    K=nmod_mat([list(map(red,r)) for r in old]+[row],P)
    rows=next(r for r in combinations(range(9),4) if nmod_mat([[int(K[i,k]) for k in range(8)] for i in r],P).rank()==4)
    cols=next(c for c in combinations(range(1,8),4) if nmod_mat([[int(K[i,k]) for k in c] for i in rows],P).det())
    ix=[*rows,9];cx=[*cols,0];minor=nmod_mat([[int(K[i,k]) for k in cx] for i in ix],P)
    assert row[0] and minor.det() and K.rank()==5
    assert all((sum(red(x)*v for x,v in zip(r[:8],fill))-red(r[8]))%P==0 for r in old)
    residual=(row[-1]-sum(x*y for x,y in zip(row,fill)))%P
    shift=residual*pow(row[0],-1,P)%P
    return dict(prime=P,new_test='B7 first hard flag, 3321 raised k1 B0',marked_contacts_and_inner=marked,
        GX_outer_Q=read(wall)['total'],full_first_higher=row,columns=mm['columns'],minor_rows=[mm['rows'][i] for i in rows]+['higher'],
        minor_columns=[mm['columns'][k] for k in cx],minor_matrix=minor.tolist(),minor_det=int(minor.det()),
        characteristic_zero_ranks_H_HGX=[5,5],old_fill_residual_mod_p=residual,additional_h0_fill_mod_p=shift,
        characteristic_zero_membership='The old nine-row identity over Q persists after adding the exact new residual divided by the new nonzero h0 coordinate times h0. This rule includes either quintic continuation in the allowed image.',
        sha256={f.name:digest(f) for f in files})
if __name__=='__main__':print(json.dumps(main(),indent=1,default=int))
