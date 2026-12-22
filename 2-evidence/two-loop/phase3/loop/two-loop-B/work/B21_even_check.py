"""Independent dense four-form/metric propagator products for the two- and three-Hessian reductions."""
import argparse
from functools import cache
from B21_common import WORK,controls,record,timing,perf_counter,json
from B21_form import OPEN as PURE
from B21_pair_form import OPEN as PAIR
from B21_cartesian_check import read_chosen
from B21_hessian import HS,dual
from A0012_physical_kernels import free
from flint import fmpz_mat,fmpq

def main(verify,three):
    controls();tic=perf_counter();two=json.loads((WORK/'B21-all-one-two-marks.json').read_bytes())['raw_Cartesian_block_holdouts']
    cases=[]
    for m,f,a,b,n,d in two:
        off=1 if f==0 else 12
        cases.append((f,[(1,m,off+a),(0,127^m,off+b)],fmpq(n,d)))
    if three:
        doc=json.loads((WORK/'B21-all-three-form.json').read_bytes())
        for m,u,role,key,n,d in doc['polynomial_coefficient_holdouts']:
            a,rest=divmod(key,77*77);b,c=divmod(rest,77);v=127^m^u
            mats=[(1,m,12+a),(0,u,12+b),(0,v,12+c)] if role==0 else [(0,u,12+a),(1,m,12+b),(0,v,12+c)]
            cases.append((2,mats,fmpq(n,d)*(-1 if c<11 else 1)))
    chosen={}
    for i,path in enumerate((PURE,PAIR)):
        ids={89*m+x for t,arr,y in cases for side,m,x in arr if side==i}
        chosen[i]=read_chosen(path,[165]*(89*128),ids)
    @cache
    def mat(side,m,idx):
        d,rr=chosen[side][89*m+idx];n=66 if idx<12 else 165
        a=[0]*(165*n)
        for i,r in enumerate(rr):
            for j,z in r.items():a[n*i+j]=z
        return fmpz_mat(165,n,a),d
    gc=fmpz_mat(free()[0].toarray().tolist());gh=fmpz_mat(66,66)
    for h,(i,j) in enumerate(HS):
        g=HS.index(tuple(sorted((dual[i],dual[j]))));gh[h,g]=9*(1+(i==j))
        if dual[i]==j:
            for o,(a,b) in enumerate(HS):
                if dual[a]==b:gh[h,o]-=2
    out=[]
    for mode,arr,want in cases:
        controls();vals=[mat(*q) for q in arr]
        if mode<2:
            (A,da),(B,db)=vals;Q=gc*A*(gc if mode else gh);R=B;den=da*db*(1 if mode else 9)
        else:
            (A,da),(B,db),(C,dc)=vals;Q=gc*B*gc*A*gc;R=C;den=da*db*dc
        z=fmpq(sum(v*w for v,w in zip(Q.entries(),R.entries())),den)
        assert z==want and z,(mode,arr,z,want)
        out.append([mode,arr,str(z)])
    assert out
    res=dict(independent_dense_matrix_products=out,comparison='Exact integer matrix multiplication of each 165-dimensional form inverse and the complete trace-subtracted 66-dimensional graviton inverse, independent of the native sparse coordinate cycle lists.')
    name='even-marks-Cartesian-check' if three else 'two-even-Cartesian-check'
    print(record(name,res,verify),len(out),flush=True)
    timing(name,dict(wall_seconds=perf_counter()-tic),verify)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--verify',action='store_true');p.add_argument('--three',action='store_true')
    a=p.parse_args();main(a.verify,a.three)

