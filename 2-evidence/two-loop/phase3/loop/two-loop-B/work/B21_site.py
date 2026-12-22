"""Exact rank-six external waves, full seven-boson perturbiner and the dressed four-form density."""
import argparse
from itertools import combinations
from math import gcd
from B21_common import WORK, controls, record, timing, sha256, perf_counter, process_time
from A0022_seven_bosons import momenta, spinwaves, density, M4
from A0022_boson_tree import Packet, indices, deriv, dualform
from A0022_compiled_maxwell import all_sources, inner, wedge3
from A0021_fixture import eta, dot, dual
from flint import fmpq, fmpq_mat
import numpy as np


def site():
    ps,seed,mass=momenta()
    eye=np.eye(11,dtype=np.int64)
    u,v,z=eye[[4,9,10]]
    neutral=np.outer(u,v)+np.outer(v,u)-2*np.outer(z,z)
    hs=[np.outer(u,u),np.outer(v,v),neutral,neutral,neutral]
    H={i:fmpq_mat((eta@h@eta).tolist()) for i,h in enumerate(hs)}
    for i,h in enumerate(hs):
        assert not np.any(h@eta@ps[i]) and not np.trace(eta@h)
    C={}
    for i,side in [(5,2),(6,7)]:
        p=ps[i]
        axes=[eye[j] for j in (0,5,1,6,3,8)]
        ref=next(a for a in axes if dot(a,p))
        basis=[dot(ref,p)*e-dot(e,p)*ref for e in axes]
        candidates=basis+[a+b for a,b in combinations(basis,2)]
        tangent=next(x for x in candidates if dot(x,x))
        assert not dot(tangent,p)
        blade=wedge3([v,eye[side],tangent])
        assert blade
        C[i]=dualform(blade)
    return ps,Packet(ps[:7],H,C),spinwaves(ps[7:]),seed,mass


def data():
    start,cpu=perf_counter(),process_time()
    ps, pack, spins, seed, mass = site()
    current_time = perf_counter()-start
    rank = fmpq_mat([p.tolist() for p in ps]).rank()
    assert rank == 6 and len(mass)==246 and min(map(abs,mass))>0
    assert not np.any(sum(ps)) and all(dot(v,v)==0 for v in ps)
    singled={i:pack.h[1<<i] for i in range(7)}
    forms={i:pack.c[1<<i] for i in range(7)}
    begin=perf_counter()
    doubled=Packet([2*p for p in ps[:7]],singled,forms)
    for m in range(1,128):
        assert pack.value(m)==doubled.value(m)
    hom_time=perf_counter()-begin
    rows=[]
    for m in range(1,128):
        cur,metric=pack.value(m)
        rows.append(dict(mask=m,metric=metric,three_form=cur,
                         curvature_four_form={str(k):str(v) for k,v in sorted(pack.F[m].items())},
                         metric_density=str(pack.V[m]),mass=int(dot(sum(ps[j] for j in indices(m)),sum(ps[j] for j in indices(m))))))
    phys=dict(seed=seed,rank=rank,momenta=[v.tolist() for v in ps],
              spin_waves=[[[int(i),int(v[i])] for i in np.flatnonzero(v)] for v in spins],
              twice_charges=[[4,0],[-4,0],[0,0],[0,0],[0,0],[-2,2],[-2,-2],[-1,1],[1,-1]],
              minimum_abs_proper_mass=int(min(map(abs,mass))),proper_independent_masses=len(mass),
              number_of_scaled_current_equalities=127, currents=rows)
    mat,counts,dhash,seconds=density(pack)
    # Independent bilinear reconstruction on arbitrary 4-forms using decomposable entries
    # and reverse input/output. Includes the complete seven-mark matrix.
    b={M4[i]:fmpq((7*i+5)%13-6) for i in range(len(M4))}
    c={M4[i]:fmpq((3*i+11)%17-8) for i in range(len(M4))}
    ab=all_sources(pack,b,127);ac=all_sources(pack,c,127)
    for m in range(128):assert inner(c,ab[m])==inner(b,ac[m])
    contraction=sum((c[M4[i]]*b[M4[j]]*v for (i,j),v in mat.items()), fmpq(0))
    assert contraction==inner(c,ab[127]) and mat
    den=dict(all_masks=counts,total_density_entries=128*330**2,all_nonzeros=sum(counts),
             full_matrix_nonzeros=len(mat),full_matrix_sha256=dhash,arbitrary_bilinear=str(contraction),
             density_by_mark_count={i:sum(counts[m] for m in range(128) if m.bit_count()==i) for i in range(8)})
    clocks=dict(site_and_all_currents_seconds=current_time,doubled_currents_seconds=hom_time,all_density_seconds=seconds,
                elapsed_seconds=perf_counter()-start,process_seconds=process_time()-cpu)
    return phys,den,clocks


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--verify',action='store_true');opts=p.parse_args()
    controls();waves,den,clocks=data()
    print(record('site',waves,opts.verify),record('seven-density',den,opts.verify),flush=True)
    timing('site',clocks,opts.verify)
