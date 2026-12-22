"""Complete CC Hessian coefficients for every background mask in the representation used by the two switches."""
import argparse
from collections import defaultdict
from io import BytesIO
from itertools import combinations
from math import lcm
from struct import Struct
import gzip
from B21_common import WORK,controls,record,timing,perf_counter,sha256,json
from B21_hessian import base,K
from B21_kernels import M4,IDX,C3,C4,dual_blade,save
from B21_mixed_inputs import matrix,integer,INT
from B21_polynomial import PAIRS
from A0022_compiled_maxwell import all_sources,cs
from A0022_boson_tree import signs,dualform,deriv
from A0021_fixture import dual
from A0012_physical_kernels import IX3,M3,FULL
from flint import fmpq

OUT=WORK/'B21-outer-geometry.bin.gz'


def data():
    bg=base();start=perf_counter()
    dens=[[[] for j in range(330)] for m in range(128)]
    for j,b in enumerate(M4):
        if j%30==0:controls()
        jj,sj=dual_blade(C4[j],C4)
        for m,entries in all_sources(bg,{b:fmpq(1)},127).items():
            for k,v in entries.items():
                if v:
                    ii,si=dual_blade(C4[IDX[k]],C4)
                    dens[m][ii].append((jj,si*sj*v))
    ctime=perf_counter();buf=BytesIO();counts=[];primary_checks=[]
    for m in range(128):
        controls();nd=matrix(buf,dens[m]);F=bg.F.get(m,{})
        # C H_upper C is the lower-coordinate CS Hessian. The stored linear axis is upper momentum.
        terms=[defaultdict(dict) for i in range(11)]
        for a in range(11):
            ell=1<<dual[a]
            for z,v in F.items():
                if z&ell:continue
                w=z|ell
                for j,c in enumerate(M3):
                    if w&c:continue
                    out=FULL^(w|c);i=IX3[out]
                    coeff=signs(out,w|c)*signs(z,ell|c)*signs(ell,c)*v
                    assert j not in terms[a][i];terms[a][i][j]=coeff
        csn=0
        for a,T in enumerate(terms):
            rows=[list(T.get(i,{}).items()) for i in range(165)]
            csn+=matrix(buf,rows)
            assert all(T.get(j,{}).get(i,0)==-z for i,row in T.items() for j,z in row.items())
        if m and F:
            for j in (2,63,149):
                out=cs(F,deriv(K,{M3[j]:fmpq(1)}))
                found={M3[i]:v for i in range(165) if (v:=sum((K[dual[a]]*terms[a].get(i,{}).get(j,0) for a in range(11)),fmpq(0)))}
                assert found==out
                if out:primary_checks.append([m,j,len(out)])
        counts.append([m,nd,csn])
    return buf.getvalue(),counts,primary_checks,ctime-start


def main(verify):
    tic=perf_counter();raw,counts,checks,t=data();save(OUT,raw,verify)
    res=dict(payload_SHA256=sha256(raw).hexdigest(),densities_and_CS_by_mask=counts,independent_CS_columns=checks,
             definition='The symmetric four-form Maxwell density in raised reference form coordinates, and all 11 momentum coefficients of the complete CS Hessian between two three-form metrics, on every bosonic subset.')
    print(record('outer-geometry',res,verify),flush=True)
    timing('outer-geometry',dict(complete_Maxwell_density_seconds=t,wall_seconds=perf_counter()-tic),verify)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--verify',action='store_true');main(p.parse_args().verify)
