"""Independent dense de Donder projector checks on the coupled three-Hessian graphs."""
import argparse
from functools import cache
from B21_common import WORK,controls,record,timing,perf_counter,json
from B21_hessian import HS,dual
from B21_boson_symbol import OPEN as HH
from B21_form import OPEN as PURE
from B21_pair_form import OPEN as PAIR
from B21_cartesian_check import read_chosen
from A0012_physical_kernels import free
from flint import fmpz_mat,fmpq

def source(paired,m,out,inc,axis):
    if out==inc==0:
        assert not paired;return 2,78*m+(0 if axis==77 else 1+axis),66,False
    if out==inc==1:return paired,89*m+12+axis,165,False
    assert axis<11 or (axis==77 and out==1)
    return paired,89*m+(0 if axis==77 else axis+1),66,out==0

def main(verify):
    tic=perf_counter();controls()
    doc=json.loads((WORK/'B21-all-coupled-three.json').read_bytes())
    cases=[];ids=[set(),set(),set()]
    for m,u,role,f,g,key,n,d in doc['raw_Cartesian_holdouts']:
        a,rest=divmod(key,78**2);b,c=divmod(rest,78);v=127^m^u;ma,mb=(m,u) if not role else (u,m)
        vv=[source(1-role,ma,f,1,a),source(role,mb,g,f,b),source(0,v,g,1,c)]
        for h,i,nc,tr in vv:ids[h].add(i)
        cases.append(([m,u,role,f,g,a,b,c],vv,fmpq(n,d)*(-1 if c<11 else 1)))
    tabs=[read_chosen(path,([165]*(128*89) if h<2 else [66]*(128*78)),ids[h]) for h,path in enumerate((PURE,PAIR,HH))]
    @cache
    def get(h,i,nc,tr):
        d,rows=tabs[h][i];nr=66 if h==2 else 165;w=[0]*(nr*nc)
        for j,r in enumerate(rows):
            for k,v in r.items():w[j*nc+k]=v
        u=fmpz_mat(nr,nc,w)
        return (-u.transpose() if tr else u),d
    gc=fmpz_mat(free()[0].toarray().tolist());gh=fmpz_mat(66,66)
    for l,(i,j) in enumerate(HS):
        g=HS.index(tuple(sorted((dual[i],dual[j]))));gh[l,g]=9*(1+(i==j))
        if dual[i]==j:
            for s,(a,b) in enumerate(HS):
                if dual[a]==b:gh[l,s]-=2
    gs=(gh,gc);checks=[]
    for tag,vv,want in cases:
        controls();f,g=tag[3:5];(A,da),(B,db),(C,dc)=[get(*z) for z in vv]
        q=gs[g]*B*gs[f]*A*gc
        val=fmpq(sum(u*v for u,v in zip(q.entries(),C.entries())),da*db*dc*(1 if f else 9)*(1 if g else 9))
        assert val==want and val,(tag,val,want)
        checks.append([tag,str(val)])
    assert checks
    res=dict(independent_Cartesian_integer_matrix_checks=checks,
        description='Multiply the open 165- and 66-dimensional operator matrices and full inverse metrics directly. This uses the standard rank-66 trace-subtracted graviton metric; the native contraction independently realizes its trace subtraction as a 67th intermediate polarization.')
    print(record('coupled-Cartesian-check',res,verify),len(checks),flush=True)
    timing('coupled-Cartesian-check',dict(wall_seconds=perf_counter()-tic),verify)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--verify',action='store_true');main(p.parse_args().verify)

